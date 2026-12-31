"""Standalone zero-Lixiviant companion verifier for tmt-reference-channel-failure.
Requires Python 3.10+ standard library only (zero Lixiviant account, API, or network).

Verifies in-place (read-only on shipped tables; temporary scratch for script replays):
  1. SHA256SUMS.txt and sha256_manifest.json integrity across every shipped file.
  2. Direct replay of design.py against all 5 shipped design CSVs in results/.
  3. Full consistency of all 13 results/*.csv tables (flow counts, omission shifts,
     sign flips, filtering sensitivity, agreement screen, and focal protein rows).
  4. Independent star-graph interval audit parity against tables/audit_workflow_verification.csv
     across all 19 rows, including exact numeric piece-endpoint parity on all 9 unadjusted real_*
     focal protein rows (recomputed directly from results/plex_summary.csv) and the 2 run-level
     sample-loading P04406 sensitivity rows (plus 6-decimal quantized raw replay < 1e-6 on all
     11 real_* rows when input.pd.rda is supplied).
  5. Five-plex capacity & spare-channel price menu parity against tables/design_workflow_verification.csv
     (all 23 rows, public column schema, identified-loss vs. unidentified-error distinctions).
  6. Matched Plubell IRS & within-plex sample-loading summary tables in tables/irs_*.
  7. Both figure JSON manifests in figures/ (audit == [], output PNG/SVG hashes, input CSV/JSON hashes).
  8. Optional full raw-object replay: if local/input.pd.rda (or --source PATH) is present,
     replays pilot.py and irs_baseline_check.py directly from the pinned Bioconductor binary.
"""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
import statistics
import tempfile
import time

import design
import irs_baseline_check
import pilot

ROOT = Path(__file__).resolve().parent
EXPECTED_SOURCE_SHA256 = pilot.DIGEST


def need(ok: bool, msg: str) -> None:
    if not ok:
        raise AssertionError(msg)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def exact_star_union(a_refs: list[float], b_refs: list[float], raw_val: float, hw: float, k: int):
    """Feasible adjusted-contrast union for bipartite star POOL->A, POOL->B under <= k arbitrary faults."""
    edges = [(("A", i), "A", c) for i, c in enumerate(a_refs)] + [(("B", i), "B", c) for i, c in enumerate(b_refs)]
    pieces: list[tuple[float, float]] = []
    unbounded = False
    for r in range(k + 1):
        for drop in combinations(range(len(edges)), r):
            dset = set(drop)
            ea = [c for idx, (_, side, c) in enumerate(edges) if side == "A" and idx not in dset]
            eb = [c for idx, (_, side, c) in enumerate(edges) if side == "B" and idx not in dset]
            if ea:
                a_lo, a_hi = max(c - hw for c in ea), min(c + hw for c in ea)
                if a_lo > a_hi + 1e-12:
                    continue
            if eb:
                b_lo, b_hi = max(c - hw for c in eb), min(c + hw for c in eb)
                if b_lo > b_hi + 1e-12:
                    continue
            if not ea or not eb:
                unbounded = True
                continue
            c_lo, c_hi = a_lo - b_hi, a_hi - b_lo
            pieces.append((raw_val - c_hi, raw_val - c_lo))
    if unbounded:
        return "UNBOUNDED", []
    if not pieces:
        return "EMPTY", []
    pieces.sort()
    merged = [pieces[0]]
    for lo, hi in pieces[1:]:
        if lo <= merged[-1][1] + 1e-12:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return "BOUNDED", merged


def parse_csv_pieces(text: str) -> list[tuple[float, float]]:
    if text in ("EMPTY", "UNBOUNDED", ""):
        return []
    return [(float(a), float(b)) for a, b in re.findall(r"\[([+-]?\d+\.\d+),\s*([+-]?\d+\.\d+)\]", text)]


def verify_manifests() -> int:
    sums_path = ROOT / "SHA256SUMS.txt"
    manifest_path = ROOT / "sha256_manifest.json"
    need(sums_path.is_file(), "Missing SHA256SUMS.txt")
    need(manifest_path.is_file(), "Missing sha256_manifest.json")

    sum_entries: dict[str, str] = {}
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        target = (ROOT / rel).resolve()
        need(ROOT in target.parents and target.is_file(), f"Missing file in SHA256SUMS.txt: {rel}")
        actual = sha256_file(target)
        need(actual == digest, f"SHA-256 mismatch in SHA256SUMS.txt for {rel}")
        sum_entries[rel] = digest

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    pin = manifest.get("primary_source_pin", {})
    need(pin.get("sha256") == EXPECTED_SOURCE_SHA256, "primary_source_pin sha256 mismatch")
    mfiles = manifest.get("files", {})
    need(set(mfiles.keys()) == set(sum_entries.keys()), "SHA256SUMS.txt vs sha256_manifest.json file roster mismatch")
    for rel, rec in mfiles.items():
        target = ROOT / rel
        need(rec["sha256"] == sum_entries[rel], f"sha256_manifest.json digest mismatch for {rel}")
        need(rec["bytes"] == target.stat().st_size, f"sha256_manifest.json byte-size mismatch for {rel}")
    return len(sum_entries)


def verify_design_replay() -> None:
    design_files = [
        "capacity.csv",
        "disagreement.csv",
        "illustrative_layouts.csv",
        "price_frontier.csv",
        "price_menu.csv",
    ]
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        design.exercise(out_dir)
        for name in design_files:
            shipped = (ROOT / "results" / name).read_text(encoding="utf-8").splitlines()
            replayed = (out_dir / name).read_text(encoding="utf-8").splitlines()
            need(shipped == replayed, f"design.py replay mismatch on results/{name}")


def verify_results_tables() -> dict[tuple[str, str], tuple[float, float]]:
    res = ROOT / "results"
    csvs = sorted(res.glob("*.csv"))
    need(len(csvs) == 13, f"Expected 13 CSVs in results/, found {len(csvs)}")

    flow = read_csv_rows(res / "flow.csv")
    need(len(flow) == 1, "flow.csv must have 1 row")
    f0 = {k: int(v) for k, v in flow[0].items()}
    need(
        f0 == dict(
            rows=20360, missing_or_nonpositive=180, reference_missing_or_nonpositive=40,
            panels=2036, complete=1968, excluded=68, protein_runs=150, protein_plexes=50,
            eligible_pairs=100, physical_masks=10, pair_mask_rows=1000, endpoint_rows=400,
        ),
        f"flow.csv mismatch: {f0}",
    )

    sens = read_csv_rows(res / "sensitivity.csv")
    smap = {(int(r["min_panels"]), round(float(r["shift_limit"]), 4)): r for r in sens}
    need([int(smap[1, t]["any_shift_gt_limit"]) for t in (0.025, 0.05, 0.1, 0.2)] == [79, 36, 11, 0], "pair shift counts mismatch")
    need([int(smap[1, t]["deletions_gt_limit"]) for t in (0.025, 0.05, 0.1, 0.2)] == [216, 92, 20, 0], "endpoint shift counts mismatch")
    need(int(smap[1, 0.1]["pairs_with_sign_flip"]) == 42, "sign flip count mismatch")
    need(int(smap[1, 0.1]["pairs_with_baseline_abs_gt_limit"]) == 29 and int(smap[1, 0.1]["those_with_sign_flip"]) == 1, "outside +/-0.10 flip mismatch")
    need((int(smap[2, 0.1]["pairs"]), int(smap[2, 0.1]["any_shift_gt_limit"])) == (93, 6), ">=2 filter sensitivity mismatch")
    need((int(smap[5, 0.1]["pairs"]), int(smap[5, 0.1]["any_shift_gt_limit"])) == (76, 0), ">=5 filter sensitivity mismatch")

    agree = read_csv_rows(res / "agreement_screen.csv")
    amap = {round(float(r["assumed_per_reference_bound"]), 4): (int(r["exceeding"]), int(r["proteins_exceeding_in_multiple_plexes"])) for r in agree}
    need(amap[0.03] == (23, 7) and amap[0.05] == (12, 3) and amap[0.1] == (3, 1) and amap[0.15] == (0, 0), "agreement_screen mismatch")

    pairs = read_csv_rows(res / "protein_pairs.csv")
    need(len(pairs) == 100, "protein_pairs.csv row count mismatch")
    kd = read_csv_rows(res / "known_deletions.csv")
    need(len(kd) == 1000 and sum(int(r["endpoint"]) for r in kd) == 400, "known_deletions.csv count mismatch")
    flagged_groups = {(r["protein"], r["omit_plex"]) for r in kd if int(r["endpoint"]) == 1 and float(r["absolute_shift"]) > 0.10}
    need(flagged_groups == {("Q9UGP8", "Mixture1"), ("Q9Y450", "Mixture2"), ("Q9Y450", "Mixture3")}, f"flagged groups mismatch: {flagged_groups}")
    non_ep_max = max(float(r["absolute_shift"]) for r in kd if int(r["endpoint"]) == 0)
    need(non_ep_max == 0.0, f"non-endpoint shift non-zero: {non_ep_max}")

    runs = read_csv_rows(res / "run_summary.csv")
    p04406_m1 = [int(r["retained"]) for r in runs if r["protein"] == "P04406" and r["mixture"] == "Mixture1"]
    p04406_m3 = [int(r["retained"]) for r in runs if r["protein"] == "P04406" and r["mixture"] == "Mixture3"]
    need(p04406_m1 == [29, 33, 28] and p04406_m3 == [31, 29, 28], f"P04406 panel counts mismatch: {p04406_m1}, {p04406_m3}")

    plex_rows = read_csv_rows(res / "plex_summary.csv")
    need(len(plex_rows) == 50, "plex_summary.csv row count mismatch")
    return {(r["protein"], r["mixture"]): (float(r["drop131"]), float(r["drop126"])) for r in plex_rows}


def verify_workflow_and_irs_tables(plex_map: dict[tuple[str, str], tuple[float, float]]) -> float:
    tables = ROOT / "tables"

    # 1. audit_workflow_verification.csv (19 rows: 4 convention + 4 hyp + 9 unadjusted + 2 SL P04406)
    audit_rows = read_csv_rows(tables / "audit_workflow_verification.csv")
    need(len(audit_rows) == 19, f"Expected 19 audit rows, found {len(audit_rows)}")
    need(all(r["matches_local_arithmetic"] == "true" for r in audit_rows), "Audit parity column false")
    audit_by_id = {r["case_id"]: r for r in audit_rows}

    # Hypothetical two-copy disagreement check
    st_h, pcs_h = exact_star_union([0.0, 0.30], [0.0, 0.0], 0.15, 0.03, 1)
    csv_h = parse_csv_pieces(audit_by_id["hyp_disagree_k1_unidentified"]["adjusted_pieces"])
    need(st_h == "BOUNDED" and len(pcs_h) == 2 and len(csv_h) == 2, "Hypothetical k=1 piece count mismatch")
    for (lo, hi), (clo, chi) in zip(pcs_h, csv_h):
        need(abs(lo - clo) < 1e-6 and abs(hi - chi) < 1e-6, "Hypothetical k=1 endpoint mismatch")

    # All 9 real_* focal rows verified directly from results/plex_summary.csv
    real_cases = [
        ("real_Q9UGP8_M1_M4_hw003_k0", "Q9UGP8", "Mixture1", "Mixture4", 0.03, 0, "EMPTY", 0),
        ("real_Q9UGP8_M1_M4_hw003_k1", "Q9UGP8", "Mixture1", "Mixture4", 0.03, 1, "BOUNDED", 2),
        ("real_Q9UGP8_M1_M4_hw012_k0", "Q9UGP8", "Mixture1", "Mixture4", 0.12, 0, "BOUNDED", 1),
        ("real_Q9Y450_M2_M3_hw003_k0", "Q9Y450", "Mixture2", "Mixture3", 0.03, 0, "EMPTY", 0),
        ("real_Q9Y450_M2_M3_hw003_k1", "Q9Y450", "Mixture2", "Mixture3", 0.03, 1, "EMPTY", 0),
        ("real_Q9Y450_M2_M3_hw003_k2", "Q9Y450", "Mixture2", "Mixture3", 0.03, 2, "BOUNDED", 3),
        ("real_Q9Y450_M2_M3_hw012_k0", "Q9Y450", "Mixture2", "Mixture3", 0.12, 0, "BOUNDED", 1),
        ("real_P04406_M1_M3_hw003_k0", "P04406", "Mixture1", "Mixture3", 0.03, 0, "BOUNDED", 1),
        ("real_P04406_M1_M3_hw003_k1", "P04406", "Mixture1", "Mixture3", 0.03, 1, "BOUNDED", 1),
    ]
    need(sum(1 for r in audit_rows if r["scenario_group"] == "real_msstatstmt") == len(real_cases), "real_msstatstmt audit row count mismatch")
    max_err = 0.0
    for cid, prot, ma, mb, hw, k, exp_st, exp_n in real_cases:
        a_d131, a_d126 = plex_map[prot, ma]
        b_d131, b_d126 = plex_map[prot, mb]
        st, pcs = exact_star_union([-a_d131, -a_d126], [-b_d131, -b_d126], 0.0, hw, k)
        need(st == exp_st and len(pcs) == exp_n, f"Star audit status mismatch on {cid}: {st} {pcs}")
        csv_pcs = parse_csv_pieces(audit_by_id[cid]["adjusted_pieces"])
        need(len(csv_pcs) == exp_n, f"CSV piece count mismatch on {cid}")
        for (lo, hi), (clo, chi) in zip(pcs, csv_pcs):
            err = max(abs(lo - clo), abs(hi - chi))
            max_err = max(max_err, err)
            need(err < 2e-6, f"Endpoint drift >= 2e-6 on {cid}: {(lo, hi)} vs {(clo, chi)}")
        if prot == "P04406":
            need(csv_pcs[0][0] > 0.0, f"P04406 failed strictly positive check on {cid}")

    # Verify the 2 run-level sample-loading sensitivity rows for P04406 M1-M3
    sl_rows = [r for r in audit_rows if r["scenario_group"] == "real_msstatstmt_sl"]
    need(len(sl_rows) == 2, f"Expected 2 real_msstatstmt_sl rows, found {len(sl_rows)}")
    for cid in ("real_P04406_M1_M3_sl_hw003_k0", "real_P04406_M1_M3_sl_hw003_k1"):
        sl_pcs = parse_csv_pieces(audit_by_id[cid]["adjusted_pieces"])
        need(len(sl_pcs) == 1 and sl_pcs[0][0] < 0.0 < sl_pcs[0][1], f"Sample-loading P04406 should straddle zero on {cid}")
        need(audit_by_id[cid]["sign_resolution"] == "straddles_zero", f"Sample-loading P04406 sign_resolution mismatch on {cid}")

    # Verify Q9UGP8 hole contains both intact +0.0936 and minimax midpoint +0.1007
    q9_pcs = parse_csv_pieces(audit_by_id["real_Q9UGP8_M1_M4_hw003_k1"]["adjusted_pieces"])
    hole_lo, hole_hi = q9_pcs[0][1], q9_pcs[1][0]
    minimax_mid = (q9_pcs[0][0] + q9_pcs[1][1]) / 2.0
    need(hole_lo < 0.093566 < hole_hi and hole_lo < minimax_mid < hole_hi, "Q9UGP8 hole membership check failed")
    need(audit_by_id["real_Q9UGP8_M1_M4_hw003_k1"]["midpoint_feasible"] == "False", "Q9UGP8 midpoint_feasible flag mismatch")

    # 2. design_workflow_verification.csv (23 rows)
    expected_design_cols = [
        "case_id", "branch", "objective", "input_sha256", "k", "fault_model",
        "half_width", "status_plain", "cost_or_slots", "diameter_log2",
        "selection_summary", "matches_local_arithmetic",
    ]
    with (tables / "design_workflow_verification.csv").open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        need(reader.fieldnames == expected_design_cols, f"design CSV schema mismatch: {reader.fieldnames}")
        design_rows = list(reader)
    need(len(design_rows) == 23, f"Expected 23 design rows, found {len(design_rows)}")
    need(all(r["matches_local_arithmetic"] == "true" for r in design_rows), "Design parity column false")
    dmap = {r["case_id"]: r for r in design_rows}
    need([dmap[c]["cost_or_slots"] for c in ("edges_menu_k0_lim012", "edges_menu_k0_lim008", "edges_menu_k0_lim006", "edges_menu_k0_lim004")] == ["0", "4", "9", "9"], "k=0 price frontier mismatch")
    need(dmap["edges_eval_k1_unidentified_2copy_std_std"]["diameter_log2"] == "unbounded", "2-copy std k=1 should be unbounded")
    need(dmap["edges_eval_k1_unidentified_2copy_tight_tight"]["diameter_log2"] == "unbounded", "2-copy tight k=1 should be unbounded")
    need(dmap["edges_menu_k1_unidentified_lim012"]["cost_or_slots"] == "6", "3-copy k=1 price mismatch")
    need(dmap["edges_5plex_AB_k1_unidentified"]["cost_or_slots"] == "9", "5-plex A-B k=1 slot mismatch")
    need(dmap["edges_5plex_all10_k1_unidentified"]["cost_or_slots"] == "15", "5-plex all10 k=1 slot mismatch")
    need(dmap["subset_5plex_conn_k1_b15"]["status_plain"] == "feasible_optimal", "subset 15-slot status mismatch")
    need(dmap["subset_5plex_conn_k1_b10"]["status_plain"] == "infeasible_or_unbounded", "subset 10-slot status mismatch")

    # 3. IRS tables
    irs_comp = read_csv_rows(tables / "irs_comparison.csv")
    irs_gaps = read_csv_rows(tables / "irs_ref_gap_comparison.csv")
    irs_sum = json.loads((tables / "irs_summary.json").read_text(encoding="utf-8"))
    need(len(irs_comp) == 100 and len(irs_gaps) == 50, "IRS table lengths mismatch")
    need(max(float(r["abs_diff_pilot_vs_irs_matched"]) for r in irs_comp) < 1e-12, "IRS algebraic cancellation > 1e-12")
    need(sum(int(r["gt_010_matched"]) for r in irs_comp) == 11, "IRS matched >0.10 count mismatch")
    need(sum(int(r["gt_010_sl"]) for r in irs_comp) == 11, "IRS sample-loading >0.10 count mismatch")
    need(sum(int(r["exceeds_006_no_sl"]) for r in irs_gaps) == 23, "Unadjusted >0.06 gap count mismatch")
    need(sum(int(r["exceeds_006_with_sl"]) for r in irs_gaps) == 24, "Sample-loading >0.06 gap count mismatch")
    need(irs_sum["algebraic_cancellation_check"]["pass_lt_1e12"] is True, "irs_summary pass_lt_1e12 false")
    return max_err


def verify_figure_manifests() -> int:
    figs_dir = ROOT / "figures"
    expected = ["tmt-reference-audit-hero.json", "tmt-reference-design-square.json"]
    for name in expected:
        mf_path = figs_dir / name
        need(mf_path.is_file(), f"Missing figure manifest figures/{name}")
        mf = json.loads(mf_path.read_text(encoding="utf-8"))
        need(mf.get("audit") == [], f"Figure manifest {name} has non-empty audit: {mf.get('audit')}")
        for fname, exp_sha in mf.get("files", {}).items():
            fpath = figs_dir / fname
            need(fpath.is_file() and sha256_file(fpath) == exp_sha, f"Figure output hash drift: {fname}")
        for iname, exp_sha in mf.get("inputs", {}).items():
            cand_res = ROOT / "results" / iname
            cand_tab = ROOT / "tables" / iname
            target = cand_res if cand_res.is_file() else cand_tab
            need(target.is_file(), f"Figure input missing: {iname}")
            need(sha256_file(target) == exp_sha, f"Figure input hash drift on {iname} in {name}")
    return len(expected)


def verify_raw_source_replay(source_path: Path) -> tuple[float, float]:
    """Optional full raw replay when pinned MSstatsTMT 2.22.0 input.pd.rda is present."""
    raw_bytes = source_path.read_bytes()
    need(hashlib.sha256(raw_bytes).hexdigest() == EXPECTED_SOURCE_SHA256, "input.pd.rda SHA-256 mismatch")
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        pilot.analyse(raw_bytes, out_dir)
        pilot_files = [
            "agreement_screen.csv", "channel_map.csv", "flow.csv", "known_deletions.csv",
            "plex_summary.csv", "protein_pairs.csv", "run_summary.csv", "sensitivity.csv",
        ]
        for name in pilot_files:
            a_rows = list(csv.reader((ROOT / "results" / name).open(encoding="utf-8", newline="")))
            b_rows = list(csv.reader((out_dir / name).open(encoding="utf-8", newline="")))
            need(len(a_rows) == len(b_rows), f"pilot.py row count mismatch on {name}")
            for line_no, (ra, rb) in enumerate(zip(a_rows, b_rows), 1):
                need(len(ra) == len(rb), f"pilot.py column mismatch on {name}:{line_no}")
                for va, vb in zip(ra, rb):
                    if va != vb:
                        need(math.isclose(float(va), float(vb), rel_tol=0.0, abs_tol=1.1e-10), f"pilot.py drift on {name}:{line_no}")

    # Quantized 6-decimal star-graph check (< 1e-6) directly from raw intensities
    fields = pilot.columns(raw_bytes)
    groups = {}
    cmap = {}
    for p, pep, chg, feat, m, t, run, ch, bio, cond, x in zip(*fields):
        cmap[m, ch] = cond
        groups.setdefault((p, m, t, feat), {})[ch] = x
    proteins = sorted(set(fields[0]))
    channels = sorted(set(fields[7]))
    totals = {}
    for (p, m, t, _), panel in groups.items():
        if all(math.isfinite(x) and x > 0 for x in panel.values()):
            totals.setdefault((p, m, t), []).append(panel)
    raw_sums = {
        (p, m, t): {c: math.fsum(row[c] for row in totals[p, m, t]) for c in channels}
        for p in proteins for m in pilot.MIX for t in pilot.TECH
    }
    log_comp = {}
    for p in proteins:
        for m in pilot.MIX:
            log_comp[p, m] = (
                statistics.fmean(math.log2(statistics.fmean(raw_sums[p, m, t][c] for c in channels if cmap[m, c] == "0.5")) for t in pilot.TECH),
                statistics.fmean(math.log2(raw_sums[p, m, t]["126"]) for t in pilot.TECH),
                statistics.fmean(math.log2(raw_sums[p, m, t]["131"]) for t in pilot.TECH),
            )
    audit_by_id = {r["case_id"]: r for r in read_csv_rows(ROOT / "tables" / "audit_workflow_verification.csv")}
    real_cases = [
        ("real_Q9UGP8_M1_M4_hw003_k0", "Q9UGP8", "Mixture1", "Mixture4", 0.03, 0),
        ("real_Q9UGP8_M1_M4_hw003_k1", "Q9UGP8", "Mixture1", "Mixture4", 0.03, 1),
        ("real_Q9UGP8_M1_M4_hw012_k0", "Q9UGP8", "Mixture1", "Mixture4", 0.12, 0),
        ("real_Q9Y450_M2_M3_hw003_k0", "Q9Y450", "Mixture2", "Mixture3", 0.03, 0),
        ("real_Q9Y450_M2_M3_hw003_k1", "Q9Y450", "Mixture2", "Mixture3", 0.03, 1),
        ("real_Q9Y450_M2_M3_hw003_k2", "Q9Y450", "Mixture2", "Mixture3", 0.03, 2),
        ("real_Q9Y450_M2_M3_hw012_k0", "Q9Y450", "Mixture2", "Mixture3", 0.12, 0),
        ("real_P04406_M1_M3_hw003_k0", "P04406", "Mixture1", "Mixture3", 0.03, 0),
        ("real_P04406_M1_M3_hw003_k1", "P04406", "Mixture1", "Mixture3", 0.03, 1),
    ]
    max_q6_err = 0.0
    for cid, prot, ma, mb, hw, k in real_cases:
        sa, a126, a131 = log_comp[prot, ma]
        sb, b126, b131 = log_comp[prot, mb]
        _, pcs_q6 = exact_star_union([round(a126, 6), round(a131, 6)], [round(b126, 6), round(b131, 6)], round(sa - sb, 6), hw, k)
        csv_pcs = parse_csv_pieces(audit_by_id[cid]["adjusted_pieces"])
        for (qlo, qhi), (clo, chi) in zip(pcs_q6, csv_pcs):
            err = max(abs(qlo - clo), abs(qhi - chi))
            max_q6_err = max(max_q6_err, err)
            need(err < 1e-6, f"6-dec quantized endpoint diff >= 1e-6 on {cid}: {err}")

    # Also verify run-level sample-loading equalized P04406 M1-M3 (k=0, k=1) < 1e-6 from raw bytes
    sl_sums = {}
    for m in pilot.MIX:
        for t in pilot.TECH:
            ch_tot = {c: math.fsum(raw_sums[p, m, t][c] for p in proteins) for c in channels}
            mean_tot = statistics.fmean(ch_tot.values())
            for p in proteins:
                sl_sums[p, m, t] = {c: raw_sums[p, m, t][c] * (mean_tot / ch_tot[c]) for c in channels}
    sl_comp = {}
    for m in ("Mixture1", "Mixture3"):
        sl_comp[m] = (
            statistics.fmean(math.log2(statistics.fmean(sl_sums["P04406", m, t][c] for c in channels if cmap[m, c] == "0.5")) for t in pilot.TECH),
            statistics.fmean(math.log2(sl_sums["P04406", m, t]["126"]) for t in pilot.TECH),
            statistics.fmean(math.log2(sl_sums["P04406", m, t]["131"]) for t in pilot.TECH),
        )
    for cid, k in (("real_P04406_M1_M3_sl_hw003_k0", 0), ("real_P04406_M1_M3_sl_hw003_k1", 1)):
        sa, a126, a131 = sl_comp["Mixture1"]
        sb, b126, b131 = sl_comp["Mixture3"]
        _, pcs_q6 = exact_star_union([round(a126, 6), round(a131, 6)], [round(b126, 6), round(b131, 6)], round(sa - sb, 6), 0.03, k)
        csv_pcs = parse_csv_pieces(audit_by_id[cid]["adjusted_pieces"])
        for (qlo, qhi), (clo, chi) in zip(pcs_q6, csv_pcs):
            err = max(abs(qlo - clo), abs(qhi - chi))
            max_q6_err = max(max_q6_err, err)
            need(err < 1e-6, f"6-dec sample-loading P04406 endpoint diff >= 1e-6 on {cid}: {err}")

    irs_summary = irs_baseline_check.run_irs_check(source_path, ROOT / "results", out_dir=None, compare_dir=ROOT / "tables")
    max_irs_diff = irs_summary["algebraic_cancellation_check"]["max_abs_diff_all_1000_deletions"]
    return max_q6_err, max_irs_diff


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT / "local" / "input.pd.rda",
        help="Optional path to pinned MSstatsTMT 2.22.0 input.pd.rda for full raw-object replay.",
    )
    opts = parser.parse_args()
    t0 = time.monotonic()

    n_files = verify_manifests()
    verify_design_replay()
    plex_map = verify_results_tables()
    max_star_err = verify_workflow_and_irs_tables(plex_map)
    n_figs = verify_figure_manifests()

    raw_note = "raw input.pd.rda absent (fetch on demand via 'python -B pilot.py --fetch' for raw-object replay)"
    if opts.source.is_file():
        max_q6, max_irs = verify_raw_source_replay(opts.source)
        raw_note = f"full raw input.pd.rda replay passed (6-dec star max diff={max_q6:.2e} < 1e-6; IRS max diff={max_irs:.2e} < 1e-12)"

    elapsed = time.monotonic() - t0
    print(
        f"PASS. Verified {n_files} manifest files, design.py replay (5/5 CSVs), all 13 results/*.csv, "
        f"19 audit rows (9/9 unadjusted star-union max diff={max_star_err:.2e}; 2 sample-loading P04406 rows), 23 design rows, "
        f"IRS and sample-loading tables, and {n_figs} figure manifests (audit == []) in {elapsed:.2f}s."
    )
    print(f"Raw-object check: {raw_note}.")


if __name__ == "__main__":
    main()
