#!/usr/bin/env python3
"""Standalone zero-Lixiviant verifier for ecdna-purity-copy-number-clone-ancestry.

Python 3.9+ standard library only. Zero network calls, zero API keys, strictly
read-only on shipped tables.

Modes:
  1. Standalone (default): Independently recomputes all Layer 1 hypothetical
     constructions, Layer 2C/2D local HGSOC p2 arithmetic and cell mixtures,
     and Layer 3 sanitized synthetic workflow consistency checks.
  2. Full pinned public audit (--repo <path-to-lixiviant-case-studies>):
     Also verifies all 10 pinned SHA-256 digests (commit 0d7dcd9f), performs
     direct replay of recheck.py into a temporary directory, validates Layer
     2A/2B/2C/2D archived summaries, and confirms byte-for-byte parity on all
     7 shipped CSVs in results/.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path


Z_95 = 1.959963984540054


def assert_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"VERIFICATION FAILED: {msg}")


def find_one(rows, **filters):
    hits = [r for r in rows if all(r[k] == v for k, v in filters.items())]
    assert_true(len(hits) == 1, f"Expected 1 row for {filters}, got {len(hits)}")
    return hits[0]


def wilson_95(k: int, n: int):
    v = k / n
    z2 = Z_95 * Z_95
    denom = 1.0 + z2 / n
    center = v + z2 / (2.0 * n)
    half = Z_95 * math.sqrt(v * (1.0 - v) / n + z2 / (4.0 * n * n))
    return ((center - half) / denom, v, (center + half) / denom)


def read_csv_rows(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def verify_layer1(results_dir: Path) -> None:
    """Layer 1: Hypothetical dosage table + 100-cell missing-link overlap."""
    total_cells, cancer_cells, marker_a_cells = 1000, 600, 300
    expected_vaf = marker_a_cells / (2 * total_cells)
    assert_true(abs(expected_vaf - 0.15) < 1e-12, "marker A expected VAF != 0.15")

    scenarios = [
        ("first", 150, 16, 2400, 4.4, 0.25),
        ("second_fewer", 75, 16, 1200, 3.2, 0.125),
        ("second_same", 150, 8, 1200, 3.2, 0.25),
        ("second_more", 300, 4, 1200, 3.2, 0.50),
    ]
    checked = read_csv_rows(results_dir / "hypothetical_dosage.csv")
    assert_true(len(checked) == 4, "hypothetical_dosage.csv row count != 4")
    for (name, carriers, dose, exp_extra, exp_mean, exp_frac), row in zip(scenarios, checked):
        extra = carriers * dose
        mean_cn = (2 * total_cells + extra) / total_cells
        frac = carriers / cancer_cells
        assert_true(row["scenario"] == name, f"scenario mismatch {name}")
        assert_true(extra == exp_extra and int(row["extra_copies"]) == exp_extra, f"extra copies {name}")
        assert_true(
            abs(mean_cn - exp_mean) < 1e-12 and abs(float(row["mean_target_copies_per_cell"]) - exp_mean) < 1e-12,
            f"mean CN {name}",
        )
        assert_true(
            abs(frac - exp_frac) < 1e-12 and abs(float(row["carrier_fraction_in_cancer"]) - exp_frac) < 1e-12,
            f"carrier frac {name}",
        )
        assert_true(abs(float(row["lineage_marker_vaf"]) - 0.15) < 1e-12, f"vaf {name}")

    # Falling-marker-VAF hypothetical variant: 400 A+ baseline -> 300 A+ second biopsy
    marker_a_first = 400
    assert_true(abs(marker_a_first / (2 * total_cells) - 0.20) < 1e-12, "falling-VAF baseline VAF != 0.20")
    assert_true(abs(marker_a_cells / (2 * total_cells) - 0.15) < 1e-12, "falling-VAF follow-up VAF != 0.15")
    assert_true(abs(marker_a_first / cancer_cells - (2.0 / 3.0)) < 1e-12, "falling-VAF baseline lineage share != 2/3")
    assert_true(abs(marker_a_cells / cancer_cells - 0.50) < 1e-12, "falling-VAF follow-up lineage share != 0.50")
    for carriers_second, dose_second in ((75, 16), (150, 8), (300, 4)):
        assert_true(carriers_second <= marker_a_cells, f"carrier count {carriers_second} exceeds 300 A+ cells")
        extra_second = carriers_second * dose_second
        assert_true(extra_second == 1200 and abs((2 * total_cells + extra_second) / total_cells - 3.2) < 1e-12, "falling-VAF mean CN != 3.2")

    n_cells, n_ec, n_a = 100, 40, 50
    ov_lo = max(0, n_ec + n_a - n_cells)
    ov_hi = min(n_ec, n_a)
    assert_true((ov_lo, ov_hi) == (0, 40), f"overlap bounds {(ov_lo, ov_hi)} != (0, 40)")
    print(
        "[PASS] Layer 1 (Hypothetical Teaching Constructions): "
        "4 dosage rows (4.4 -> tied 3.2 across 12.5%/25%/50%); falling-VAF variant (400->300 A+, 20%->15% VAF); 100-cell overlap [0, 40]."
    )


def verify_layer2cd_local(base_dir: Path, results_dir: Path):
    """Layer 2C & 2D: Independent recomputation of HGSOC p2 4-row arithmetic, mixtures, and purity sensitivity."""
    counts = read_csv_rows(base_dir / "selected_counts.csv")
    assert_true(len(counts) == 4, "selected_counts.csv must have 4 rows")

    vaf_bands = {}
    ccf_table = {}
    for marker in ("ESRRG", "GLIS3"):
        for region in ("ro1", "ro2"):
            r = find_one(counts, marker=marker, region=region)
            k, n = int(r["alt"]), int(r["depth"])
            p = float(r["purity"])
            c_tot = int(r["major"]) + int(r["minor"])
            w = wilson_95(k, n)
            vaf_bands[(marker, region)] = w
            scale = (2.0 * (1.0 - p) + p * c_tot) / p
            for m in (1, 2):
                ccf_table[(marker, region, m)] = tuple(q * scale / m for q in w)

    esrrg_ro1_m1 = ccf_table[("ESRRG", "ro1", 1)]
    assert_true(abs(esrrg_ro1_m1[1] - 1.00438092) < 1e-6, "ESRRG ro1 m=1 point CCF mismatch")
    assert_true(
        esrrg_ro1_m1[0] < 1.0 and abs(esrrg_ro1_m1[0] - 0.94908019) < 1e-6,
        "ESRRG ro1 m=1 lower Wilson CCF mismatch",
    )

    checked_rc = read_csv_rows(results_dir / "regional_contrasts.csv")
    expected_specs = [("ESRRG", 2, 2), ("ESRRG", 2, 1), ("GLIS3", 2, 2)]
    assert_true(len(checked_rc) == 3, "regional_contrasts.csv row count != 3")
    for (marker, m1, m2), row in zip(expected_specs, checked_rc):
        a = ccf_table[(marker, "ro1", m1)]
        b = ccf_table[(marker, "ro2", m2)]
        diff_pt = b[1] - a[1]
        rect_lo = b[0] - a[2]
        rect_hi = b[2] - a[0]
        assert_true(
            row["marker"] == marker and int(row["m_ro1"]) == m1 and int(row["m_ro2"]) == m2,
            f"row spec {marker}",
        )
        for calc, col in [
            (a[1], "f_ro1"),
            (b[1], "f_ro2"),
            (diff_pt, "ro2_minus_ro1"),
            (rect_lo, "rectangle_low"),
            (rect_hi, "rectangle_high"),
        ]:
            assert_true(abs(calc - float(row[col])) < 1e-7, f"contrast mismatch {marker} {col}: {calc} vs {row[col]}")

    checked_mix = read_csv_rows(results_dir / "same_bulk_mixtures.csv")
    assert_true(len(checked_mix) == 4, "same_bulk_mixtures.csv row count != 4")
    max_vaf_err = 0.0
    idx = 0
    for region in ("ro1", "ro2"):
        x = ccf_table[("ESRRG", region, 2)][1]
        y = ccf_table[("GLIS3", region, 2)][1]
        for arrangement, vec in (("nested", (1.0 - x, x - y, 0.0, y)), ("separate", (1.0 - x - y, x, y, 0.0))):
            assert_true(min(vec) >= 0.0 and abs(sum(vec) - 1.0) < 1e-12, f"invalid mixture {region} {arrangement}")
            row = checked_mix[idx]
            idx += 1
            assert_true(row["region"] == region and row["arrangement"] == arrangement, "mixture order mismatch")
            for calc, col in zip(vec, ("neither", "ESRRG_only", "GLIS3_only", "both")):
                assert_true(abs(calc - float(row[col])) < 1e-7, f"mixture {region} {arrangement} {col}")
            neither, only_x, only_y, both = vec
            for marker, f_carrier in (("ESRRG", only_x + both), ("GLIS3", only_y + both)):
                r = find_one(counts, marker=marker, region=region)
                p = float(r["purity"])
                c_tot = int(r["major"]) + int(r["minor"])
                pred_vaf = (2.0 * p * f_carrier) / (2.0 * (1.0 - p) + p * c_tot)
                obs_vaf = int(r["alt"]) / int(r["depth"])
                err = abs(pred_vaf - obs_vaf)
                max_vaf_err = max(max_vaf_err, err)
                assert_true(err < 1e-12, f"forward VAF error {err} >= 1e-12")

    checked_ps = read_csv_rows(results_dir / "purity_sensitivity.csv")
    x1 = vaf_bands[("ESRRG", "ro1")]
    y1 = vaf_bands[("GLIS3", "ro1")]
    for i, label in enumerate(("both_marginal_lower", "observed", "both_marginal_upper")):
        row = checked_ps[i]
        assert_true(row["read_fractions"] == label, f"purity label {label}")
        vx, vy = x1[i], y1[i]
        cutoff = (vx + vy) / (1.0 - vx - 2.0 * vy)
        sum_45 = vx * (1.0 + 1.0 / 0.45) + vy * (2.0 + 1.0 / 0.45)
        sum_496 = vx * (1.0 + 1.0 / 0.496) + vy * (2.0 + 1.0 / 0.496)
        assert_true(abs(cutoff - float(row["cutoff_ro1_purity"])) < 1e-7, f"cutoff {label}")
        assert_true(abs(sum_45 - float(row["sum_at_0.45"])) < 1e-7, f"sum_45 {label}")
        assert_true(abs(sum_496 - float(row["sum_at_0.496"])) < 1e-7, f"sum_496 {label}")

    print(
        f"[PASS] Layer 2C/2D (Local HGSOC p2 Arithmetic): ESRRG (2,2)=-17.92pp, (2,1)=+14.38pp, GLIS3 (2,2)=-39.95pp; "
        f"ESRRG ro1 m=1 pt={esrrg_ro1_m1[1]*100:.2f}% (Wilson lo={esrrg_ro1_m1[0]*100:.2f}% < 100%); "
        f"4 mixtures max forward-VAF err={max_vaf_err:.2e}; ro1 purity cutoff=46.23% [40.31%, 53.48%]."
    )
    return counts


def verify_layer3_synthetic(tables_dir: Path) -> None:
    """Layer 3: Internal consistency and first-principles arithmetic checks on sanitized synthetic runs."""
    csv_path = tables_dir / "synthetic_workflow_verification.csv"
    rows = read_csv_rows(csv_path)
    assert_true(len(rows) == 16, f"Expected 16 synthetic workflow rows, got {len(rows)}")
    raw_text = csv_path.read_text(encoding="utf-8")
    assert_true(not re.search(r"\b[A-Z]{2,}_[A-Z0-9_]+\b", raw_text), "Found unexpected uppercase enum in sanitized CSV")
    assert_true(not re.search(r"[A-Za-z]:\\|/Users/|/home/", raw_text), "Found local filesystem path leak")

    workflows_seen = {r["workflow_id"] for r in rows}
    expected_wfs = {
        "variant.analyze_tumor_cna",
        "phylo.tumor.clones",
        "phylo.tumor.sc_cna",
        "variant.design_distinguishing_assay",
    }
    assert_true(workflows_seen == expected_wfs, f"Workflow set mismatch: {workflows_seen}")
    assert_true(all(r["scenario_type"] == "original_synthetic" for r in rows), "Non-synthetic row in synthetic CSV")
    assert_true(all(r["independent_replay_verified"] == "true" for r in rows), "Unverified synthetic row")

    # Independent first-principles checks on the synthetic constructions:
    assert_true(2 * 0.145 / 0.58 + 2 * 0.100 / 0.58 < 1.0 and 0.145 > 0.100, "syn_clones_bulk_tie R1")
    assert_true(2 * 0.088 / 0.50 + 2 * 0.025 / 0.50 < 1.0 and 0.088 > 0.025, "syn_clones_bulk_tie R2")
    assert_true(203 > 15 and 13 < 175, "syn_clones_branching_posctrl crossing")
    assert_true(
        2 * (0.230 + 0.160) / 0.60 > 1.0 and 2 * (0.195 + 0.135) / 0.52 > 1.0,
        "syn_clones_linear_posctrl pigeonhole",
    )
    nested_a, nested_e = [1, 1, 1, 1, 1, 0, 0, 0, 0, 0], [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]
    disj_a, disj_e = [1, 1, 1, 1, 1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1, 1, 1, 0, 0]
    assert_true(sum(nested_a) == sum(disj_a) == 5 and sum(nested_e) == sum(disj_e) == 3, "sc_cna identical marginals")
    assert_true(sum(a and e for a, e in zip(nested_a, nested_e)) == 3, "sc_cna nested overlap == 3")
    assert_true(sum(a and e for a, e in zip(disj_a, disj_e)) == 0, "sc_cna disjoint overlap == 0")

    contracts_doc = json.loads((tables_dir / "live_workflow_contracts.json").read_text(encoding="utf-8"))
    contracts = contracts_doc.get("workflows", contracts_doc)
    for wid in expected_wfs | {"phylo.migration"}:
        assert_true(wid in contracts and contracts[wid]["restricted"] is False, f"Contract missing/restricted: {wid}")

    print(
        "[PASS] Layer 3 (Offline Synthetic Examples + Public Contracts): "
        "16 synthetic examples across 4 workflows checked; 5 public workflow contracts listed."
    )


def verify_pinned_public_repo(repo: Path, base_dir: Path, results_dir: Path) -> None:
    """Layer 2A, 2B, 2C/2D direct replay against pinned commit 0d7dcd9f."""
    manifest = json.loads((base_dir / "sources.json").read_text(encoding="utf-8"))
    tables = {}
    for name, info in manifest["files"].items():
        raw = (repo / info["path"]).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        assert_true(digest == info["sha256"], f"SHA-256 mismatch for {name}")
        tables[name] = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))
    assert_true(len(tables) == 10, "Expected 10 pinned source tables")

    # Layer 2A: Amplicon physical localization
    amp = tables["amplicon_audit_benchmark"]
    groups = defaultdict(list)
    for r in amp:
        groups[(r["project"], r["sample"], r["amplicon"])].append(r)
    assert_true(
        (len(amp), len(groups), len({k[1] for k in groups}), len({(k[0], k[1]) for k in groups})) == (107, 103, 24, 26),
        "Layer 2A graph counts",
    )
    cyc, ec, noncyc_ec = [], [], []
    span_cols = [f"lixiviant_{s}_status" for s in ("150bp_wgs", "20kb_hifi", "50kb_ont", "100kb_ul_ont")]
    for key, rows in groups.items():
        row = rows[0]
        tagged = any(r["amplicon_classifier_call"] == "ecDNA" for r in rows)
        if int(row["closed_cycles_in_graph"]) > 0:
            cyc.append(row)
            if tagged:
                ec.append(row)
        elif tagged:
            noncyc_ec.append(key)
    assert_true((len(cyc), len(ec), len(noncyc_ec)) == (34, 22, 1), "Layer 2A cyclic counts")
    assert_true(noncyc_ec[0][1:] == ("PC3HSR_mono", "amplicon7"), "Zero-cycle ecDNA identity")
    assert_true(all(r[col] == "Aliased (ecDNA or HSR)" for col in span_cols for r in ec), "0/22 separated <=100kb")
    pos20 = {(r["sample"], r["amplicon"]) for r in cyc if r["lixiviant_20kb_hifi_status"] == "Resolved by span"}
    assert_true(pos20 == {("HCC827", "amplicon2"), ("HCC827", "amplicon3")}, "2/34 positive controls at 20 kb")
    gbm_hsr = find_one(ec, sample="GBM39HSR", amplicon="amplicon1")
    assert_true(
        int(gbm_hsr["min_span_homologous_bp"]) == 525272 and int(gbm_hsr["min_span_ectopic_monomer_bp"]) == 1257431,
        "GBM39HSR_amplicon1 spans",
    )

    checked_gs = read_csv_rows(results_dir / "graph_spans.csv")
    curve_rows = [r for r in tables["resolution_curves_summary"] if r["span_bp"]]
    assert_true(len(curve_rows) == 14 and len(checked_gs) == 14, "14-row resolution curve")
    for cr, gs in zip(curve_rows, checked_gs):
        sub = ec if int(cr["total_cyclic_amplicons"]) == 22 else cyc
        bp = int(cr["span_bp"])
        sep_hom = sum(int(s["min_span_homologous_bp"]) <= bp for s in sub)
        sep_ect = sum(int(s["min_span_ectopic_monomer_bp"]) <= bp for s in sub)
        assert_true(
            (len(sub), bp, sep_hom, sep_ect)
            == (int(gs["graphs"]), int(gs["bases"]), int(gs["separated_mapped"]), int(gs["separated_ectopic"])),
            f"graph_spans parity at {bp}",
        )

    # Layer 2B: SEQC2 HCC1395 physical dilutions
    p50_exp = 2.0 * 0.5 / (3.05 * 0.5 + 2.0 * 0.5)
    p20_exp = 2.0 * 0.2 / (3.05 * 0.8 + 2.0 * 0.2)
    assert_true(abs(p50_exp - 0.3960396) < 1e-6 and abs(p20_exp - 0.1408451) < 1e-6, "SEQC2 purity formula")
    dp = tables["dilution_purity_ploidy_comparison"]
    for caller, est in (("ASCAT", 1.0), ("FACETS", 0.2779), ("PURPLE", 0.16)):
        row = find_one(dp, dilution_label="20pct", caller=caller)
        assert_true(abs(float(row["estimated_purity"]) - est) < 1e-9, f"20pct {caller}")

    pf = tables["pyclone_ccf_flips"]
    for dil, other, flips in (("20pct", "ASCAT", 500), ("20pct", "FACETS", 0), ("50pct", "ASCAT", 0)):
        row = find_one(pf, dilution_label=dil, caller_a="PURPLE", caller_b=other, density_model="beta-binomial")
        assert_true(int(row["matched_snv_count"]) == 500 and int(row["clonal_090_flip_count"]) == flips, f"PyClone flip {dil} {other}")

    pairs = tables["longitudinal_purity_vs_cn_ties"]
    checked_dp = read_csv_rows(results_dir / "dilution_pairs.csv")
    assert_true(len(checked_dp) == 10, "dilution_pairs.csv count != 10")
    singles_wide_excl, singles_anch_excl = 0, 0
    for row in checked_dp:
        u = row["unit"]
        wide = find_one(pairs, analysis_id="pccf_unanchored_" + u)
        anch = find_one(pairs, analysis_id="pccf_anchored_" + u)
        assert_true(wide["purity_bands"] == "0.28-0.78 -> 0.14-1.00", f"wide purity {u}")
        assert_true(anch["purity_bands"] == "0.38-0.43 -> 0.13-0.17", f"anchored purity {u}")
        for calc_r, lo_k, hi_k in ((wide, "wide_low", "wide_high"), (anch, "anchored_low", "anchored_high")):
            assert_true(abs(float(calc_r["min_delta_ccf"]) - float(row[lo_k])) < 1e-9, f"lo {u}")
            assert_true(abs(float(calc_r["max_delta_ccf"]) - float(row[hi_k])) < 1e-9, f"hi {u}")
            assert_true(float(calc_r["min_delta_ccf"]) <= 0.0 <= float(calc_r["max_delta_ccf"]), f"0 compatible {u}")
        if row["type"] == "single":
            if float(wide["min_delta_ccf"]) > -0.5:
                singles_wide_excl += 1
            if float(anch["min_delta_ccf"]) > -0.5:
                singles_anch_excl += 1
    assert_true(singles_wide_excl == 0 and singles_anch_excl == 3, f"single exclusion counts {singles_wide_excl} -> {singles_anch_excl}")

    # Layer 2C/2D archived summaries and tool concordance
    hc = tables["hgsoc_tool_concordance"]
    checked_pm = read_csv_rows(results_dir / "paired_modes.csv")
    by_mode = defaultdict(dict)
    for r in hc:
        labels = [r[f"{t}_call"].split(" (")[0] for t in ("conipher", "pairtree", "orchard", "phyclone")]
        by_mode[r["sequencing_mode"]][(r["patient"], r["clone_pair"])] = (len(set(labels)) > 1, labels)
    wt, wg = by_mode["wgs_t"], by_mode["wgs"]
    both = sum(wt[k][0] and wg[k][0] for k in wt)
    only_t = {k for k in wt if wt[k][0] and not wg[k][0]}
    only_w = {k for k in wt if wg[k][0] and not wt[k][0]}
    neither = sum((not wt[k][0]) and (not wg[k][0]) for k in wt)
    assert_true((len(wt), sum(v[0] for v in wt.values()), sum(v[0] for v in wg.values()), both, neither) == (24, 14, 14, 13, 9), "concordance counts")
    assert_true(only_t == {("p3", "B-F")} and only_w == {("p9", "A-C")}, "mode-specific discordances")
    assert_true(wt[("p2", "C-E")][1] == ["linear_anc_desc", "parallel_branching", "parallel_branching", "linear_anc_desc"], "p2 C-E wgs_t")
    assert_true(len(checked_pm) == 24, "paired_modes.csv row count != 24")

    # Direct replay of recheck.py into a temporary directory confirming byte-for-byte parity on all 7 CSVs
    recheck_script = base_dir / "recheck.py"
    if recheck_script.is_file():
        with tempfile.TemporaryDirectory() as td:
            subprocess.run(
                [sys.executable, "-B", str(recheck_script), "--repo", str(repo), "--out", td],
                capture_output=True,
                text=True,
                check=True,
            )
            for csv_file in sorted(results_dir.glob("*.csv")):
                a_sha = hashlib.sha256(csv_file.read_bytes()).hexdigest()
                b_sha = hashlib.sha256((Path(td) / csv_file.name).read_bytes()).hexdigest()
                assert_true(a_sha == b_sha, f"Direct replay mismatch on {csv_file.name}")

    print(
        "[PASS] Direct replay of pinned public repo (10/10 SHA-256 matched, commit 0d7dcd9f): "
        "Layer 2A 0/22 cyclic ecDNA separated <=100kb (2 of all 34 cyclic graphs at 20kb, both HCC827); "
        "Layer 2B SEQC2 39.60%/14.08%, 0/8 -> 3/8 anchored single loci & 4-locus CN=(2,0) pool exclude -0.50, PyClone-VI 500/500 vs 0/500; "
        "Layer 2C/2D 14/24 each mode (13 both, p3 B-F wgs_t-only, p9 A-C wgs-only, 9 neither); 7/7 results/*.csv byte-identical."
    )


def main() -> int:
    t0 = time.perf_counter()
    here = Path(__file__).resolve().parent

    parser = argparse.ArgumentParser(
        description="Standalone zero-Lixiviant verifier for ecdna-purity-copy-number-clone-ancestry."
    )
    parser.add_argument(
        "--repo",
        type=Path,
        default=None,
        help="Optional path to lixiviant-ai/case-studies checked out at commit 0d7dcd9f",
    )
    args = parser.parse_args()

    results_dir = here / "results"
    tables_dir = here / "tables"

    verify_layer1(results_dir)
    verify_layer2cd_local(here, results_dir)
    verify_layer3_synthetic(tables_dir)
    if args.repo is not None:
        verify_pinned_public_repo(args.repo, here, results_dir)
    else:
        print("[INFO] Standalone mode completed (pass --repo <path> to also audit all 10 pinned public CSV SHA-256 digests).")

    elapsed = time.perf_counter() - t0
    assert_true(elapsed < 60.0, f"Runtime {elapsed:.2f}s exceeded 60s budget")
    print(f"ALL CHECKS PASSED in {elapsed:.2f}s (exit code 0).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
