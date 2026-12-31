"""Matched Internal Reference Scaling (IRS; Plubell et al., 2017) baseline check
on the exact same 1,968 complete feature groups from MSstatsTMT 2.22.0 input.pd.rda.

Computes two explicitly labeled IRS variants using only the Python 3.10+ standard library:
  (a) Matched pre-reference IRS (no extra within-plex sample-loading adjustment):
      explicitly forms the common geometric-mean target G_p across all 15 runs and
      verifies algebraic cancellation of G_p from every cross-plex log2 contrast
      (max |diff| < 1e-12 vs pilot.py across all 100 intact pairs and 1,000 deletions).
  (b) IRS + within-plex sample-loading (SL) channel-total normalization across the
      10 channels of each run (summed over the 10 teaching proteins) as a sensitivity
      check on both the 11 >0.10 shifts and the 23/50 duplicate reference gaps.

Usage:
    python -B irs_baseline_check.py --fetch --compare
    python -B irs_baseline_check.py --source local/input.pd.rda --compare
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
from itertools import combinations
import json
import math
from pathlib import Path
import statistics
import struct
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
REV = "f19cc088e979b3b8d4b657de60778f9266055466"
URL = f"https://raw.githubusercontent.com/bioc/MSstatsTMT/{REV}/data/input.pd.rda"
DIGEST = "3803ec126bb93dc050c81991862817f4de11fec5bb1d5f80c907169367b51e16"
REFS = ("126", "131")
MIX = tuple(f"Mixture{i}" for i in range(1, 6))
TECH = ("1", "2", "3")
NAMES = "ProteinName PeptideSequence Charge PSM Mixture TechRepMixture Run Channel BioReplicate Condition Intensity".split()


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def read_input_pd(path: Path):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == DIGEST, "SHA-256 mismatch on input.pd.rda")
    f = io.BytesIO(gzip.decompress(data))

    def number():
        return struct.unpack(">i", f.read(4))[0]

    def chars():
        require(number() % 256 == 9, "string required")
        n = number()
        require(n >= 0, "missing label")
        return f.read(n).decode("utf8")

    def attr(name):
        require((number(), number(), chars()) == (1026, 1, name), name)

    def strings():
        require(number() == 16, "character vector")
        return [chars() for _ in range(number())]

    require(f.read(7) == b"RDX3\nX\n", "unexpected header")
    require(number() == 3, "wrong version")
    f.read(8)
    require(f.read(number()) == b"UTF-8", "encoding")
    attr("input.pd")
    require((number() % 256, number()) == (19, 11), "unexpected data frame")
    values = [strings() for _ in range(9)]
    require(number() == 781, "expected factor")
    n = number()
    codes = struct.unpack(f">{n}i", f.read(4 * n))
    attr("levels")
    levels = strings()
    values.append([levels[i - 1] for i in codes])
    attr("class")
    require(strings() == ["factor"] and number() == 254, "unexpected condition")
    require((number(), number()) == (14, n), "intensity")
    values.append(struct.unpack(f">{n}d", f.read(8 * n)))
    attr("names")
    require(strings() == NAMES and all(len(x) == n for x in values), "fields/lengths")
    return values


def run_irs_variant(proteins, channels, channel_map, run_sums, label):
    """Run Plubell-style IRS forming geometric-mean targets across all 15 runs."""
    masks = [("none", "none")] + [(m, c) for m in MIX for c in REFS]
    plex_vals = {}
    for p in proteins:
        for om, oc in masks:
            refs_per_run = {}
            for m in MIX:
                drop = oc if m == om else "none"
                active = [c for c in REFS if c != drop]
                for t in TECH:
                    refs_per_run[m, t] = statistics.fmean(run_sums[p, m, t][c] for c in active)
            log_g_p = statistics.fmean(math.log(v) for v in refs_per_run.values())
            g_p = math.exp(log_g_p)
            for m in MIX:
                sample_ch = [c for c in channels if channel_map[m, c] == "0.5"]
                run_log2 = []
                for t in TECH:
                    irs_factor = g_p / refs_per_run[m, t]
                    sample_irs = statistics.fmean(run_sums[p, m, t][c] * irs_factor for c in sample_ch)
                    run_log2.append(math.log2(sample_irs))
                plex_vals[p, m, om, oc] = statistics.fmean(run_log2)

    ref_gaps = {}
    for p in proteins:
        for m in MIX:
            g = statistics.fmean(
                math.log2(run_sums[p, m, t]["126"] / run_sums[p, m, t]["131"])
                for t in TECH
            )
            ref_gaps[p, m] = abs(g)

    deletions = {}
    pairs = {}
    for p in proteins:
        for a, b in combinations(MIX, 2):
            full = plex_vals[p, a, "none", "none"] - plex_vals[p, b, "none", "none"]
            ep_afters = []
            any_flip = 0
            worst_omit = None
            worst_shift = -1.0
            worst_after = None
            for om in MIX:
                for oc in REFS:
                    after = plex_vals[p, a, om, oc] - plex_vals[p, b, om, oc]
                    change = after - full
                    ep = int(om in (a, b))
                    flip = int(full * after < 0)
                    deletions[p, a, b, om, oc] = dict(
                        both=full, after=after, change=change,
                        abs_shift=abs(change), endpoint=ep, strict_sign_flip=flip,
                    )
                    if ep:
                        ep_afters.append(after)
                        if flip:
                            any_flip = 1
                        if abs(change) > worst_shift:
                            worst_shift = abs(change)
                            worst_omit = f"{om}-{oc}"
                            worst_after = after
            pairs[p, a, b] = dict(
                both=full,
                min_after=min(ep_afters),
                max_after=max(ep_afters),
                max_abs_shift=worst_shift,
                worst_omit=worst_omit,
                worst_after=worst_after,
                any_sign_flip=any_flip,
            )
    return dict(label=label, pairs=pairs, deletions=deletions, ref_gaps=ref_gaps)


def run_irs_check(source_path: Path, results_dir: Path, out_dir: Path | None = None, compare_dir: Path | None = None):
    fields = read_input_pd(source_path)
    groups = defaultdict(dict)
    channel_map = {}
    for p, peptide, charge, feature, m, t, run, ch, bio, cond, x in zip(*fields):
        channel_map[m, ch] = cond
        groups[p, m, t, feature][ch] = x

    proteins = sorted(set(fields[0]))
    channels = sorted(set(fields[7]))
    totals = defaultdict(list)
    for (p, m, t, _), panel in groups.items():
        if all(math.isfinite(x) and x > 0 for x in panel.values()):
            totals[p, m, t].append(panel)

    raw_sums = {}
    for p in proteins:
        for m in MIX:
            for t in TECH:
                kept = totals[p, m, t]
                raw_sums[p, m, t] = {c: math.fsum(row[c] for row in kept) for c in channels}

    prot_cond_profile = {}
    for p in proteins:
        cond_ratios = defaultdict(list)
        for m in MIX:
            for t in TECH:
                norm_mean = statistics.fmean(raw_sums[p, m, t][c] for c in REFS)
                for cond_name in ("1", "0.667", "0.5", "0.125", "Norm"):
                    cs = [c for c in channels if channel_map[m, c] == cond_name]
                    cond_ratios[cond_name].append(
                        statistics.fmean(raw_sums[p, m, t][c] for c in cs) / norm_mean
                    )
        prot_cond_profile[p] = {k: round(statistics.fmean(v), 4) for k, v in cond_ratios.items()}

    direct_norm = {}
    for p in proteins:
        for m in MIX:
            for drop in ("none", *REFS):
                xs = []
                for t in TECH:
                    sample = statistics.fmean(raw_sums[p, m, t][c] for c in channels if channel_map[m, c] == "0.5")
                    denom = statistics.fmean(raw_sums[p, m, t][c] for c in REFS if c != drop)
                    xs.append(math.log2(sample / denom))
                direct_norm[p, m, drop] = statistics.fmean(xs)

    irs_matched = run_irs_variant(proteins, channels, channel_map, raw_sums, "irs_matched_no_sl")

    max_diff_intact = 0.0
    max_diff_all_1000 = 0.0
    max_diff_non_endpoint = 0.0
    for p in proteins:
        for a, b in combinations(MIX, 2):
            direct_full = direct_norm[p, a, "none"] - direct_norm[p, b, "none"]
            max_diff_intact = max(max_diff_intact, abs(irs_matched["pairs"][p, a, b]["both"] - direct_full))
            for om in MIX:
                for oc in REFS:
                    direct_after = (
                        direct_norm[p, a, oc if om == a else "none"]
                        - direct_norm[p, b, oc if om == b else "none"]
                    )
                    max_diff_all_1000 = max(
                        max_diff_all_1000,
                        abs(irs_matched["deletions"][p, a, b, om, oc]["after"] - direct_after),
                    )
                    if om not in (a, b):
                        max_diff_non_endpoint = max(
                            max_diff_non_endpoint,
                            abs(irs_matched["deletions"][p, a, b, om, oc]["change"]),
                        )

    require(max_diff_intact < 1e-12, f"Intact IRS mismatch: {max_diff_intact}")
    require(max_diff_all_1000 < 1e-12, f"Deletion IRS mismatch: {max_diff_all_1000}")
    require(max_diff_non_endpoint < 1e-12, f"Non-endpoint IRS drift: {max_diff_non_endpoint}")

    max_diff_csv_pairs = 0.0
    with (results_dir / "protein_pairs.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            key = (row["protein"], row["left"], row["right"])
            max_diff_csv_pairs = max(
                max_diff_csv_pairs,
                abs(float(row["both"]) - irs_matched["pairs"][key]["both"]),
                abs(float(row["max_abs_shift"]) - irs_matched["pairs"][key]["max_abs_shift"]),
            )
    max_diff_csv_del = 0.0
    with (results_dir / "known_deletions.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            key = (row["protein"], row["left"], row["right"], row["omit_plex"], row["omit_channel"])
            max_diff_csv_del = max(
                max_diff_csv_del,
                abs(float(row["after"]) - irs_matched["deletions"][key]["after"]),
                abs(float(row["change"]) - irs_matched["deletions"][key]["change"]),
            )

    sl_sums = {}
    sl_channel_ratios_126_131 = {}
    for m in MIX:
        for t in TECH:
            ch_tot = {c: math.fsum(raw_sums[p, m, t][c] for p in proteins) for c in channels}
            mean_tot = statistics.fmean(ch_tot.values())
            sl_channel_ratios_126_131[m, t] = math.log2(ch_tot["126"] / ch_tot["131"])
            for p in proteins:
                sl_sums[p, m, t] = {c: raw_sums[p, m, t][c] * (mean_tot / ch_tot[c]) for c in channels}

    irs_sl = run_irs_variant(proteins, channels, channel_map, sl_sums, "irs_with_within_plex_sl")

    def summarize_variant(v):
        ps = v["pairs"]
        ds = v["deletions"]
        gs = v["ref_gaps"]
        thresholds = (0.025, 0.05, 0.10, 0.20)
        pair_gt = {str(tau): sum(r["max_abs_shift"] > tau for r in ps.values()) for tau in thresholds}
        ep_gt = {str(tau): sum(r["abs_shift"] > tau for r in ds.values() if r["endpoint"]) for tau in thresholds}
        sign_flips = sum(r["any_sign_flip"] for r in ps.values())
        big_010 = [r for r in ps.values() if abs(r["both"]) > 0.10]
        big_010_flips = sum(r["any_sign_flip"] for r in big_010)
        flagged_pairs = sorted(
            [(k, r["max_abs_shift"], r["worst_omit"], r["both"], r["min_after"], r["max_after"])
             for k, r in ps.items() if r["max_abs_shift"] > 0.10],
            key=lambda x: -x[1],
        )
        flagged_groups_010 = sorted({
            (k[0], k[3]) for k, r in ds.items() if r["endpoint"] and r["abs_shift"] > 0.10
        })
        gap_counts = {}
        gap_multi_prot = {}
        for eps in (0.01, 0.02, 0.025, 0.03, 0.05, 0.10, 0.15):
            fl = [k for k, g in gs.items() if g > 2 * eps]
            per_p = Counter(k[0] for k in fl)
            gap_counts[str(eps)] = len(fl)
            gap_multi_prot[str(eps)] = sum(q > 1 for q in per_p.values())
        return dict(
            pairs_gt_threshold=pair_gt,
            endpoint_deletions_gt_threshold=ep_gt,
            pairs_with_sign_flip=sign_flips,
            pairs_baseline_abs_gt_010=len(big_010),
            pairs_baseline_abs_gt_010_sign_flip=big_010_flips,
            flagged_pairs_gt_010_count=len(flagged_pairs),
            flagged_groups_gt_010=flagged_groups_010,
            top_flagged_pairs=[
                dict(protein=k[0], left=k[1], right=k[2], max_abs_shift=round(ms, 6),
                     worst_omit=wo, both=round(b, 6), min_after=round(lo, 6), max_after=round(hi, 6))
                for k, ms, wo, b, lo, hi in flagged_pairs
            ],
            ref_gap_exceeding_2eps=gap_counts,
            proteins_exceeding_in_ge2_plexes=gap_multi_prot,
            max_ref_gap=round(max(gs.values()), 6),
        )

    sum_matched = summarize_variant(irs_matched)
    sum_sl = summarize_variant(irs_sl)

    comp_rows = []
    for p in proteins:
        for a, b in combinations(MIX, 2):
            m_rec = irs_matched["pairs"][p, a, b]
            s_rec = irs_sl["pairs"][p, a, b]
            direct_full = direct_norm[p, a, "none"] - direct_norm[p, b, "none"]
            comp_rows.append(dict(
                protein=p, left=a, right=b,
                pilot_both=f"{direct_full:.10f}",
                irs_matched_both=f"{m_rec['both']:.10f}",
                abs_diff_pilot_vs_irs_matched=f"{abs(direct_full - m_rec['both']):.3e}",
                irs_matched_max_abs_shift=f"{m_rec['max_abs_shift']:.10f}",
                irs_matched_worst_omit=m_rec["worst_omit"],
                irs_matched_any_sign_flip=str(m_rec["any_sign_flip"]),
                irs_sl_both=f"{s_rec['both']:.10f}",
                irs_sl_min_after=f"{s_rec['min_after']:.10f}",
                irs_sl_max_after=f"{s_rec['max_after']:.10f}",
                irs_sl_max_abs_shift=f"{s_rec['max_abs_shift']:.10f}",
                irs_sl_worst_omit=s_rec["worst_omit"],
                irs_sl_any_sign_flip=str(s_rec["any_sign_flip"]),
                gt_010_matched=str(int(m_rec["max_abs_shift"] > 0.10)),
                gt_010_sl=str(int(s_rec["max_abs_shift"] > 0.10)),
            ))

    gap_rows = []
    for p in proteins:
        for m in MIX:
            g_m = irs_matched["ref_gaps"][p, m]
            g_s = irs_sl["ref_gaps"][p, m]
            gap_rows.append(dict(
                protein=p, mixture=m,
                abs_log2_ref_gap_no_sl=f"{g_m:.10f}",
                abs_log2_ref_gap_with_sl=f"{g_s:.10f}",
                delta_sl_minus_no_sl=f"{(g_s - g_m):.10f}",
                exceeds_006_no_sl=str(int(g_m > 0.06)),
                exceeds_006_with_sl=str(int(g_s > 0.06)),
                exceeds_010_no_sl=str(int(g_m > 0.10)),
                exceeds_010_with_sl=str(int(g_s > 0.10)),
                exceeds_020_no_sl=str(int(g_m > 0.20)),
                exceeds_020_with_sl=str(int(g_s > 0.20)),
            ))

    summary = dict(
        input_sha256=DIGEST,
        complete_feature_groups=sum(len(v) for v in totals.values()),
        protein_condition_mean_ratios_vs_norm=prot_cond_profile,
        sl_run_log2_total_126_over_131={f"{m}_T{t}": round(v, 6) for (m, t), v in sorted(sl_channel_ratios_126_131.items())},
        algebraic_cancellation_check=dict(
            max_abs_diff_intact_100=max_diff_intact,
            max_abs_diff_all_1000_deletions=max_diff_all_1000,
            max_abs_diff_non_endpoint_600=max_diff_non_endpoint,
            max_abs_diff_vs_10dec_pairs_csv=max_diff_csv_pairs,
            max_abs_diff_vs_10dec_deletions_csv=max_diff_csv_del,
            pass_lt_1e12=bool(max_diff_intact < 1e-12 and max_diff_all_1000 < 1e-12),
        ),
        irs_matched_no_sl=sum_matched,
        irs_with_within_plex_sl=sum_sl,
        sl_caveat=(
            "Within-plex SL channel totals in input.pd.rda are summed over only the 10 teaching "
            "proteins (not a full proteome background), so SL sensitivity here tests only whether "
            "channel-total differences across those 10 proteins explain the duplicate-reference gaps."
        ),
    )

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        with (out_dir / "irs_comparison.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(comp_rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(comp_rows)
        with (out_dir / "irs_ref_gap_comparison.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(gap_rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(gap_rows)
        (out_dir / "irs_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    if compare_dir is not None:
        saved_comp = list(csv.DictReader((compare_dir / "irs_comparison.csv").open(encoding="utf-8")))
        require(len(saved_comp) == len(comp_rows), "irs_comparison.csv row count mismatch")
        for idx, (srow, crow) in enumerate(zip(saved_comp, comp_rows), 1):
            for k in crow:
                if k == "abs_diff_pilot_vs_irs_matched":
                    require(float(srow[k]) < 1e-12 and float(crow[k]) < 1e-12, f"IRS diff >= 1e-12 line {idx}")
                elif srow[k] != crow[k]:
                    require(
                        math.isclose(float(srow[k]), float(crow[k]), rel_tol=0.0, abs_tol=1.1e-10),
                        f"irs_comparison.csv mismatch line {idx} col {k}: {srow[k]} vs {crow[k]}",
                    )
        saved_gap = list(csv.DictReader((compare_dir / "irs_ref_gap_comparison.csv").open(encoding="utf-8")))
        require(len(saved_gap) == len(gap_rows), "irs_ref_gap_comparison.csv row count mismatch")
        for idx, (srow, crow) in enumerate(zip(saved_gap, gap_rows), 1):
            for k in crow:
                if srow[k] != crow[k]:
                    require(
                        math.isclose(float(srow[k]), float(crow[k]), rel_tol=0.0, abs_tol=1.1e-10),
                        f"irs_ref_gap_comparison.csv mismatch line {idx} col {k}: {srow[k]} vs {crow[k]}",
                    )

    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT / "local" / "input.pd.rda")
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--out", type=Path, default=ROOT / "replayed_irs")
    parser.add_argument("--fetch", action="store_true", help="Download pinned MSstatsTMT 2.22.0 input.pd.rda if absent.")
    parser.add_argument("--compare", action="store_true", help="Compare recomputed IRS tables against tables/*.csv.")
    opts = parser.parse_args()

    if opts.fetch and not opts.source.exists():
        with urlopen(URL, timeout=90) as response:
            data = response.read(2_000_000)
        require(hashlib.sha256(data).hexdigest() == DIGEST, "Downloaded input.pd.rda SHA-256 mismatch")
        opts.source.parent.mkdir(parents=True, exist_ok=True)
        with opts.source.open("xb") as f:
            f.write(data)
    if not opts.source.exists():
        parser.error("Supply --source or use --fetch. See README.md.")

    summary = run_irs_check(
        opts.source,
        opts.results,
        out_dir=opts.out,
        compare_dir=(ROOT / "tables") if opts.compare else None,
    )
    print(
        f"PASS. Matched IRS algebraic max diff = {summary['algebraic_cancellation_check']['max_abs_diff_all_1000_deletions']:.2e} "
        f"(< 1e-12 across 100 pairs and 1,000 deletions); "
        f"within-plex SL keeps {summary['irs_with_within_plex_sl']['flagged_pairs_gt_010_count']}/100 >0.10 pairs "
        f"and {summary['irs_with_within_plex_sl']['ref_gap_exceeding_2eps']['0.03']}/50 >0.06 duplicate gaps."
    )


if __name__ == "__main__":
    main()
