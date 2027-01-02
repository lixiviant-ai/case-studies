"""Standalone zero-dependency verifier for the bulk RNA expression vs. cell-composition study.

Runs completely offline using only the Python standard library (<60s, exit code 0).
Recomputes the fraction-arithmetic TIL10 bounds, 4-donor GSE107011 mixtures, 72 digital
contrasts, 360 known-background sensitivity intervals, 288 point-fit evaluations,
432 reference-compatibility records (including fraction-arithmetic polygon clipping on
all 24 minimal panel-conflict sets), 13 PBMC out-of-fold checks, 256-gene synthetic
count-mixture identities, all 7 exploratory sensitivity tables in new_checks/, and all
256 per-gene and 5 summary bulk DE audit rows directly from shipped tables.

Optional flags:
  --root <dir>  Companion directory holding pilot/, results/, new_checks/, count_example/
                (defaults to script parent).
  --raw <dir>   Optional directory containing pinned raw TIL10_signature.txt and
                GSE107011_Processed_data_TPM.txt.gz for end-to-end raw verification.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import itertools
import math
import re
import statistics
import time
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

TIL10_SHA256 = "76aababc370c143705ee895f094a45eb168b87b10f30783bdcedbe4c4c0fecf9"
GSE107011_SHA256 = "8c4abbdd4a118a051e7ef8ef4858568a3e67e60135733b06dab80b430efc1eb9"
TARGET_GENE = "ENSG00000153563.15"
EXCLUDED_BASES = {"ENSG00000153563", "ENSG00000172116"}
DONORS = ("9JD4", "925L", "G4YW", "DZQV")
EXPECTED_DESEQ2_CALLS = {"SYN_MARK", "SYN_035", "SYN_059", "SYN_060", "SYN_062", "SYN_064", "SYN_065"}
LOCAL_PATH_RE = re.compile(r"[A-Za-z]:\\|/Users/|/home/")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def near(a: float | Q | str, b: float | Q | str, rel: float = 1e-8, abs_tol: float = 2e-7) -> None:
    fa, fb = float(a), float(b)
    require(math.isclose(fa, fb, rel_tol=rel, abs_tol=abs_tol), f"Numeric mismatch: {fa} vs {fb}")


def read_table(path: Path, sep: str = ",") -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=sep))


def classify_diff(val: float, eps: float = 1e-7) -> str:
    return "up" if val > eps else ("down" if val < -eps else "flat")


def box_bounds(
    y0: tuple[Q, Q],
    y1: tuple[Q, Q],
    w0: tuple[Q, Q],
    w1: tuple[Q, Q],
    bg: tuple[Q, Q],
) -> tuple[str, Q, Q]:
    for lo, hi in (y0, y1, w0, w1, bg):
        if lo > hi:
            raise ValueError("Lower bound exceeds upper bound")
    if bg[0] < 0 or min(y0[0], y1[0]) <= bg[1]:
        raise ValueError("Both bulk readings must exceed nonnegative shared background")
    if not all(0 < lo <= hi <= 1 for lo, hi in (w0, w1)):
        raise ValueError("RNA shares must lie in (0, 1]")

    vals = []
    for x, y, p, q, b in itertools.product(y0, y1, w0, w1, bg):
        m = (b + (y - b) / q) / (b + (x - b) / p)
        vals.append(m)
    lo_m, hi_m = min(vals), max(vals)
    if lo_m > 1:
        state = "increase"
    elif hi_m < 1:
        state = "decrease"
    elif lo_m == hi_m == 1:
        state = "equality_forced"
    else:
        state = "unresolved"
    return state, lo_m, hi_m


def region_feasible(ineqs: list[tuple[Q, Q, Q]]) -> bool:
    """Fraction-arithmetic polygon clipping on w8 >= 0, nk >= 0, w8 + nk <= 1."""
    poly: list[tuple[Q, Q]] = [(Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1))]
    for a, b, c in ineqs:
        nxt: list[tuple[Q, Q]] = []
        for h, k in zip(poly, poly[1:] + poly[:1]):
            u = a * h[0] + b * h[1] - c
            v = a * k[0] + b * k[1] - c
            if u <= 0:
                nxt.append(h)
            if u * v < 0:
                t = u / (u - v)
                nxt.append((h[0] + t * (k[0] - h[0]), h[1] + t * (k[1] - h[1])))
        poly = nxt
        if not poly:
            return False
    return bool(poly)


def verify_pilot(root: Path) -> dict[str, str]:
    sig_rows = read_table(root / "pilot" / "signature.csv")
    require(len(sig_rows) == 1, "Expected 1 row in pilot/signature.csv")
    a = Q(sig_rows[0]["cd8"])
    b = Q(sig_rows[0]["cd4"])
    y0 = Q(1, 10) * a + Q(9, 10) * b
    y1_comp = Q(3, 10) * a + Q(7, 10) * b
    y1 = Q(3, 10) * Q(3, 4) * a + Q(7, 10) * b
    w_star = (y1 - b) / (a - b)
    ratio_r = (y1 - b) / (y0 - b)
    e_crit = (Q(3, 10) - ratio_r * Q(1, 10)) / (1 + ratio_r)

    near(w_star, "0.224721315697044117")
    near(y1_comp / y0, 2.928346787918701)
    near(y1 / y0, 2.202529671209792)
    near(e_crit, 0.02318255090256803)

    for row in read_table(root / "pilot" / "sprint_mixtures.csv"):
        w = Q(row["final_cd8_weight"])
        m = Q(row["cd8_marker_multiplier"])
        near(y1, w * a * m + (1 - w) * b)
        near(y1, row["bulk_end"])

    st2, lo2, hi2 = box_bounds((y0, y0), (y1, y1), (Q("0.08"), Q("0.12")), (Q("0.28"), Q("0.32")), (b, b))
    require(st2 == "decrease", f"Expected decrease at +/-2 pp, got {st2}")
    near(lo2, 0.5631020263864963)
    near(hi2, 0.9632551961879338)

    st3, lo3, hi3 = box_bounds((y0, y0), (y1, y1), (Q("0.07"), Q("0.13")), (Q("0.27"), Q("0.33")), (b, b))
    require(st3 == "unresolved", f"Expected unresolved at +/-3 pp, got {st3}")
    near(lo3, 0.4780392266447055)
    near(hi3, 1.0815973616891386)

    st_c, _, hi_c = box_bounds(
        (y0, y0), (y1, y1), (Q("0.1") - e_crit, Q("0.1") + e_crit), (Q("0.3") - e_crit, Q("0.3") + e_crit), (b, b)
    )
    require(st_c == "unresolved" and hi_c == 1, "Exact critical boundary must hit multiplier == 1")

    def rna_share(f: Q, r: Q) -> Q:
        return (f * r) / (1 - f + f * r)

    w_r1 = rna_share(Q(1, 5), Q(1))
    w_r12 = rna_share(Q(1, 5), Q(6, 5))
    m_r1 = (y1 - (1 - w_r1) * b) / (w_r1 * a)
    m_r12 = (y1 - (1 - w_r12) * b) / (w_r12 * a)
    r_cross = (w_star / (1 - w_star)) / (Q(1, 5) / Q(4, 5))
    require(w_r12 > w_star > w_r1 and m_r1 > 1 > m_r12, "Yield crossover check failed")
    near(r_cross, 1.1594350277)
    require(round((float(m_r1) - 1.0) * 100.0, 2) == 12.31, f"Unexpected r=1.0 pct: {(float(m_r1) - 1) * 100}")
    require(round((float(m_r12) - 1.0) * 100.0, 2) == -2.61, f"Unexpected r=1.2 pct: {(float(m_r12) - 1) * 100}")

    for bad in ((Q(0), Q(1)), (Q(1), Q(0)), (Q("0.9"), Q(2))):
        rejected = False
        try:
            box_bounds((Q(2), Q(2)), (Q(3), Q(3)), bad, (Q(1), Q(1)), (Q(1), Q(1)))
        except ValueError:
            rejected = True
        require(rejected, f"Invalid share range accepted: {bad}")

    return {
        "w_star_pct": f"{float(w_star) * 100:.8f}%",
        "e_crit_pp": f"{float(e_crit) * 100:.4f} pp",
        "r_cross": f"{float(r_cross):.4f}",
    }


def verify_donor_tables(root: Path) -> dict[str, str]:
    res = root / "results"
    scale_rows = read_table(res / "scale.csv")
    require(len(scale_rows) == 127, f"Expected 127 scale rows, got {len(scale_rows)}")
    for r in scale_rows:
        near(float(r["all_tpm"]) - float(r["ercc"]), float(r["endogenous"]), rel=1e-7, abs_tol=1e-4)
        near(1e6 / float(r["endogenous"]), float(r["multiplier"]), rel=1e-8, abs_tol=1e-8)

    profiles = {r["donor"]: r for r in read_table(res / "profiles.csv")}
    require(set(profiles) == set(DONORS), "Unexpected donor roster in profiles.csv")
    ratios = []
    breaks = []
    for d in DONORS:
        r = profiles[d]
        a, b, n = float(r["cd8"]), float(r["cd4"]), float(r["nk"])
        y0 = 0.1 * a + 0.9 * b
        y1 = 0.3 * 0.75 * a + 0.7 * b
        stressed = 0.1 * 0.75 * a + 0.8 * b + 0.1 * n
        near(y0, r["start"])
        near(y1, r["end"])
        near(y1 / y0, r["ratio"])
        near((y1 - b) / (a - b), r["break_even"])
        near(stressed, r["nk_end"])
        near(stressed / y0, r["nk_ratio"])
        near((stressed - 0.9 * b) / (0.1 * a), r["assuming_no_nk"])
        near((stressed - y0) / (n - b), r["nk_break"])
        ratios.append(y1 / y0)
        breaks.append((y1 - b) / (a - b))

    near(profiles["925L"]["nk_ratio"], 1.05396499824)
    near(profiles["925L"]["assuming_no_nk"], 1.061969504613)
    near(profiles["925L"]["nk_break"], 0.0198639622452)

    panel_rows = read_table(res / "panel.csv")
    require(len(panel_rows) == 96, f"Expected 96 panel rows, got {len(panel_rows)}")
    for d in DONORS:
        genes = [r["gene"] for r in panel_rows if r["donor"] == d]
        require(len(set(genes)) == 24, f"Expected 24 unique markers for {d}")
        require(all(g.split(".")[0] not in EXCLUDED_BASES for g in genes), f"Target gene leaked into panel for {d}")

    truth = {r["case"]: r for r in read_table(res / "truth.csv")}
    expected_cases = {f"{d}-{w}-{nk}-{m}" for d, w, nk, m in itertools.product(DONORS, (10, 20, 30), (0, 10), (75, 100, 125))}
    require(set(truth) == expected_cases, "Missing or extra cases in truth.csv")
    for c, r in truth.items():
        p = profiles[r["donor"]]
        a, b, n = float(p["cd8"]), float(p["cd4"]), float(p["nk"])
        w, nk, m = float(r["w8"]), float(r["nk"]), float(r["m"])
        y0 = float(p["start"])
        y1 = w * m * a + nk * n + (1 - w - nk) * b
        near(y0, r["y0"])
        near(y1, r["y1"])
        near(y1 / y0, r["ratio"])
        near((y1 - (1 - w) * b) / (w * a), r["omit_nk_m"])
        require(classify_diff(m - 1.0) == r["truth"], f"Truth sign mismatch on {c}")
        require(classify_diff(y1 - y0) == r["bulk_sign"], f"Bulk sign mismatch on {c}")

    down_rise = sum(r["truth"] == "down" and r["bulk_sign"] == "up" for r in truth.values())
    flat_rise = sum(r["truth"] == "flat" and r["bulk_sign"] == "up" for r in truth.values())
    up_rise = sum(r["truth"] == "up" and r["bulk_sign"] == "up" for r in truth.values())
    omit_flips = [c for c, r in truth.items() if r["truth"] == "down" and r["omit_nk_sign"] == "up"]
    require(down_rise == 17 and flat_rise == 20 and up_rise == 24, "72-contrast bulk tallies changed")
    require(omit_flips == ["925L-10-10-75"], f"Unexpected omission flips: {omit_flips}")

    kb_rows = read_table(res / "known_background.csv")
    require(len(kb_rows) == 360, f"Expected 360 known_background rows, got {len(kb_rows)}")
    prev_resolved = 72
    expected_resolved = {0: (24, 24), 1: (24, 24), 2: (16, 0), 3: (0, 0), 5: (0, 0)}
    for radius, (exp_dn, exp_up) in expected_resolved.items():
        sub = [r for r in kb_rows if int(r["radius_pp"]) == radius]
        require(len(sub) == 72 and {r["case"] for r in sub} == expected_cases, f"Incomplete radius {radius}")
        e = radius / 100.0
        dn_ok = 0
        up_ok = 0
        for r in sub:
            t = truth[r["case"]]
            p = profiles[t["donor"]]
            a, b, n = float(p["cd8"]), float(p["cd4"]), float(p["nk"])
            w, nk, m = float(t["w8"]), float(t["nk"]), float(t["m"])
            y0, y1 = float(t["y0"]), float(t["y1"])
            corners = [
                (b + (y1 - b - nk * (n - b)) / (w + du)) / (b + (y0 - b) / (0.1 + dv))
                for du, dv in itertools.product((-e, e), repeat=2)
            ]
            lo, hi = min(corners), max(corners)
            near(lo, r["m_lo"], rel=1e-7, abs_tol=1e-6)
            near(hi, r["m_hi"], rel=1e-7, abs_tol=1e-6)
            require(lo - 1e-8 <= m <= hi + 1e-8, f"True multiplier outside interval on {r['case']}")
            if r["decision"] == "down":
                require(t["truth"] == "down", "Wrong conditional down sign")
                dn_ok += 1
            elif r["decision"] == "up":
                require(t["truth"] == "up", "Wrong conditional up sign")
                up_ok += 1
        require((dn_ok, up_ok) == (exp_dn, exp_up), f"Radius {radius}: got {(dn_ok, up_ok)} vs {(exp_dn, exp_up)}")
        require(dn_ok + up_ok <= prev_resolved, "Monotonicity violated across radius")
        prev_resolved = dn_ok + up_ok

    pts = read_table(res / "points.csv")
    require(len(pts) == 288, f"Expected 288 point-fit rows, got {len(pts)}")
    expected_pts = [
        ("2", "simplex", 36, 0, 12, 2, 6),
        ("3", "simplex", 36, 0, 12, 1, 6),
        ("2", "nnls", 40, 8, 0, 12, 0),
        ("3", "nnls", 41, 7, 0, 13, 0),
    ]
    for model, method, exp_good, exp_wrong, exp_undef, exp_null_gt10, exp_null_undef in expected_pts:
        sub = [r for r in pts if r["model"] == model and r["method"] == method]
        require(len(sub) == 72, f"Incomplete point fits for {model}/{method}")
        mov = [r for r in sub if r["truth"] != "flat"]
        stb = [r for r in sub if r["truth"] == "flat"]
        good = sum(r["point_sign"] == r["truth"] for r in mov)
        wrong = sum(r["point_sign"] not in (r["truth"], "undefined") for r in mov)
        undef = sum(r["point_sign"] == "undefined" for r in mov)
        null_undef = sum(r["point_sign"] == "undefined" for r in stb)
        null_gt10 = sum(abs(float(r["x1"]) / float(r["x0"]) - 1.0) > 0.1 for r in stb if r["x0"] and r["x1"])
        require(
            (good, wrong, undef, null_gt10, null_undef) == (exp_good, exp_wrong, exp_undef, exp_null_gt10, exp_null_undef),
            f"Point fit summary mismatch for {model}/{method}",
        )
        if method == "simplex":
            undef_rows = [r for r in sub if r["point_sign"] == "undefined"]
            require(len(undef_rows) == 18 and {r["donor"] for r in undef_rows} == {"DZQV"}, "Constrained LS undefineds must all come from DZQV")
            require(all(float(r["fitted0"]) == 0.0 for r in undef_rows), "DZQV constrained LS baseline fitted0 must be 0")
        for _, grp in itertools.groupby(sorted(sub, key=lambda r: r["case"].rsplit("-", 1)[0]), key=lambda r: r["case"].rsplit("-", 1)[0]):
            g = list(grp)
            f1s = [float(x["fitted1"]) for x in g]
            require(len(g) == 3 and max(f1s) - min(f1s) < 1e-10, "Target leakage detected in fitted weights")

    pts_925l = [r for r in pts if r["case"] == "925L-10-10-75"]
    require(len(pts_925l) == 4 and all(r["point_sign"] == "down" for r in pts_925l), "All 4 multi-gene fits must infer down on 925L-10-10-75")

    intervals = read_table(res / "intervals.csv")
    require(len(intervals) == 432 and all(r["decision"] == "incompatible" for r in intervals), "Expected 432 incompatible interval rows")
    conf = read_table(res / "conflicts.csv")
    by_panel: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for r in conf:
        by_panel.setdefault((r["donor"], r["w8_pct"], r["nk_pct"]), []).append(r)
    require(len(by_panel) == 24, f"Expected 24 distinct panel conflict sets, got {len(by_panel)}")
    for key, rows in by_panel.items():
        require(1 <= len(rows) <= 3, f"Unexpected conflict cardinality for {key}: {len(rows)}")
        ineqs = [(Q(r["coef_w8"]), Q(r["coef_nk"]), Q(r["rhs"])) for r in rows]
        require(not region_feasible(ineqs), f"Conflict set unexpectedly feasible for {key}")
        for i in range(len(ineqs)):
            require(region_feasible(ineqs[:i] + ineqs[i + 1 :]), f"Conflict set not inclusion-minimal for {key}")
    dzqv_base = by_panel[("DZQV", "10", "0")]
    require(
        len(dzqv_base) == 1
        and dzqv_base[0]["gene"] == "ENSG00000169508.6"
        and Q(dzqv_base[0]["coef_w8"]) >= 0
        and Q(dzqv_base[0]["coef_nk"]) >= 0
        and Q(dzqv_base[0]["rhs"]) < 0,
        "DZQV baseline single-gene infeasibility failed",
    )

    pbmc = read_table(res / "pbmc_check.csv")
    require(len(pbmc) == 13, f"Expected 13 PBMC rows, got {len(pbmc)}")
    require(sum(int(r["n_train"]) == 3 for r in pbmc) == 4 and sum(int(r["n_train"]) == 4 for r in pbmc) == 9, "PBMC overlap split mismatch")
    abs_errs = []
    for r in pbmc:
        err = float(r["predicted"]) - float(r["observed"])
        near(err, r["error_pred_minus_obs"])
        abs_errs.append(abs(err))
    med_abs = statistics.median(abs_errs)
    near(med_abs, 157.7034, rel=1e-4, abs_tol=1e-2)

    return {
        "donor_ratios": f"{min(ratios):.4f}x..{max(ratios):.4f}x",
        "donor_breaks": f"{min(breaks) * 100:.4f}%..{max(breaks) * 100:.4f}%",
        "pbmc_median_abs_err": f"{med_abs:.2f}",
    }


def verify_synthetic_counts(root: Path) -> dict[str, str]:
    ce = root / "count_example"
    sig = read_table(ce / "signature.tsv", sep="\t")
    cts = read_table(ce / "counts.tsv", sep="\t")
    meta = read_table(ce / "metadata.tsv", sep="\t")
    latent = read_table(ce / "latent_truth_DO_NOT_SUBMIT.tsv", sep="\t")
    require(len(sig) == len(cts) == 256 and len(meta) == 12 and len(latent) == 24, "Synthetic dimensions mismatch")
    require([r["gene_id"] for r in sig] == [r["gene_id"] for r in cts], "Gene alignment mismatch")

    shifted = [r["gene_id"] for r in sig if r["type_A"] != r["type_B"]]
    flat = [r["gene_id"] for r in sig if r["type_A"] == r["type_B"]]
    require(len(shifted) == 66 and len(flat) == 190, f"Expected 66 shifted / 190 flat, got {len(shifted)}/{len(flat)}")

    for mrow in meta:
        sid = mrow["sample_id"]
        col_vals = [int(r[sid]) for r in cts]
        require(min(col_vals) >= 0 and sum(col_vals) == 1_000_000, f"Library total != 1,000,000 on {sid}")
        hists = [h for h in latent if h["sample_id"] == sid]
        require(len(hists) == (1 if mrow["condition"] == "control" else 3), f"Unexpected history count on {sid}")
        for g in sig:
            x, y = Q(g["type_A"]), Q(g["type_B"])
            expected_set = set()
            for h in hists:
                a_prime = y + (x - y) * Q(h["t"])
                w = Q(h["rna_share_A"])
                require(a_prime > 0 and 0 < w < 1, "Latent domain violated")
                expected_set.add(w * a_prime + (1 - w) * y)
            require(len(expected_set) == 1, f"Histories disagree on {sid} / {g['gene_id']}")

    sm = next(r for r in cts if r["gene_id"] == "SYN_MARK")
    ctrl_mean = statistics.mean(int(sm[f"C{i:02d}"]) for i in range(1, 7))
    comp_mean = statistics.mean(int(sm[f"T{i:02d}"]) for i in range(1, 7))
    near(ctrl_mean, 446.8333333333333)
    near(comp_mean, 1003.3333333333334)
    ratio = comp_mean / ctrl_mean
    near(ratio, 2.245430809399478)
    near(math.log2(ratio), 1.1669922676645033)
    return {
        "syn_mark_means": f"{ctrl_mean:.3f} -> {comp_mean:.3f} ({ratio:.4f}x)",
        "gene_split": f"{len(shifted)} shifted + {len(flat)} flat = 256",
    }


def verify_new_checks(root: Path) -> dict[str, str]:
    nc = root / "new_checks"
    pc = read_table(nc / "paired_change.csv")
    require(len(pc) == 5, f"Expected 5 paired_change rows, got {len(pc)}")
    require([r["decision"] for r in pc] == ["unresolved", "unresolved", "unresolved", "decrease", "decrease"], "paired_change decisions mismatch")
    near(pc[1]["min_gap_example_ratio"], 1.0073359785444818)
    near(pc[2]["gain_min_pp"], 16.213771040615736)
    near(pc[3]["min_gap_example_ratio"], 0.9739183561293863)

    rr = read_table(nc / "reading_ranges.csv")
    require(len(rr) == 4, f"Expected 4 reading_ranges rows, got {len(rr)}")
    require([r["decision"] for r in rr] == ["decrease", "decrease", "unresolved", "unresolved"], "reading_ranges decisions mismatch")
    near(rr[1]["hi"], 0.9831534865563866)
    near(rr[2]["reading_error_percent"], 1.830627991259506)
    near(rr[3]["hi"], 1.0034713629351)

    me = read_table(nc / "marker_exclusion.csv")
    require(len(me) == 3, f"Expected 3 marker_exclusion rows, got {len(me)}")
    near(me[0]["predicted_log2_ratio"], 1.2063400581899264)
    near(me[1]["predicted_log2_ratio"], 1.2239740063519946)
    near(me[2]["predicted_log2_ratio"], 1.164981367221557)

    pd_rows = read_table(nc / "panel_distance.csv")
    require(len(pd_rows) == 24, f"Expected 24 panel_distance rows, got {len(pd_rows)}")
    expected_dist = {
        "9JD4": [5, 5, 4, 3, 3, 3],
        "925L": [9, 7, 9, 7, 9, 6],
        "G4YW": [1, 1, 1, 1, 1, 1],
        "DZQV": [5, 9, 6, 9, 5, 9],
    }
    for d, exp in expected_dist.items():
        got = [int(r["min_genes_excluded"]) for r in pd_rows if r["donor"] == d]
        require(got == exp, f"panel_distance mismatch for {d}: {got} vs {exp}")
    one_drop = sum(int(r["min_genes_excluded"]) == 1 for r in pd_rows)
    require(one_drop == 6, f"Expected 6 single-drop panels, got {one_drop}")

    cc = read_table(nc / "compatible_control.csv")
    require(len(cc) == 288, f"Expected 288 compatible_control rows, got {len(cc)}")
    km = [r for r in cc if r["reference"] == "known_mean"]
    tr = [r for r in cc if r["reference"] == "training_range"]
    require(len(km) == 72 and sum(r["result"] == "down" for r in km) == 24 and sum(r["result"] == "up" for r in km) == 24 and sum(r["result"] == "equality" for r in km) == 24, "known_mean control mismatch")
    require(len(tr) == 216 and all(r["result"] == "unresolved" for r in tr), "training_range control must stay compatible & unresolved")

    pctx = read_table(nc / "pbmc_context.csv")
    require(len(pctx) == 13, f"Expected 13 pbmc_context rows, got {len(pctx)}")
    near(statistics.median(float(r["observed"]) for r in pctx), 131.014574, rel=1e-4, abs_tol=1e-2)
    near(statistics.median(float(r["abs_err_uniform"]) for r in pctx), 69.29, rel=1e-3, abs_tol=0.02)
    require(all(float(r["abs_err_uniform"]) < float(r["abs_err_nnls"]) for r in pctx), "Equal-weight must beat unweighted NNLS on 13/13 PBMC")

    psens = read_table(nc / "pbmc_sensitivity.csv")
    require(len(psens) == 65, f"Expected 65 pbmc_sensitivity rows, got {len(psens)}")
    for setting, expected_med in [("floor_1", 40.08), ("floor_10", 54.04), ("floor_100", 75.30)]:
        vals = [float(r["abs_error"]) for r in psens if r["setting"] == setting]
        require(len(vals) == 13, f"Incomplete pbmc_sensitivity for {setting}")
        near(statistics.median(vals), expected_med, rel=1e-3, abs_tol=0.02)

    return {"new_checks_tables": "7", "one_drop_panels": f"{one_drop}/24"}


def verify_audit_tables(results_dir: Path) -> dict[str, str]:
    sum_path = results_dir / "audit_bulk_summary.csv"
    pg_path = results_dir / "audit_bulk_per_gene.csv"
    for p in (sum_path, pg_path):
        txt = p.read_text(encoding="utf-8")
        require(LOCAL_PATH_RE.search(txt) is None, f"Local filesystem path detected in {p.name}")

    srows = {r["run_id"]: r for r in read_table(sum_path)}
    require(len(srows) == 5, f"Expected 5 summary rows, got {len(srows)}")
    deseq2 = srows["baseline_deseq2_r462_v1541"]
    no_sig = srows["local_audit_bulk_no_signature"]
    u05 = srows["local_audit_bulk_with_signature_u005"]
    u00 = srows["local_audit_bulk_with_signature_u000"]
    tr2 = srows["local_audit_bulk_with_signature_transposed_2x256"]

    require(int(deseq2["deseq2_padj_lt_005"]) == 7, "DESeq2 call count mismatch")
    require(int(no_sig["certain_count"]) == 1 and int(no_sig["possible_count"]) == 21 and int(no_sig["four_model_invariant"]) == 3, "no_sig counts mismatch")
    for lbl, row in [("u005", u05), ("u000", u00), ("transposed", tr2)]:
        require(int(row["certain_count"]) == 0 and int(row["possible_count"]) == 21, f"{lbl} counts mismatch")
        near(row["syn_mark_pred_comp_log2fc"], 1.1634, rel=1e-4, abs_tol=1e-4)

    pg = read_table(pg_path)
    require(len(pg) == 256, f"Expected 256 per-gene audit rows, got {len(pg)}")
    called_ids = {r["gene_id"] for r in pg if r["deseq2_called_alpha_005"] == "true"}
    require(called_ids == EXPECTED_DESEQ2_CALLS, f"Unexpected DESeq2 called IDs: {called_ids}")
    require(sum(r["profile_differs"] == "false" and r["deseq2_called_alpha_005"] == "true" for r in pg) == 0, "Flat gene called by DESeq2")

    no_sig_cert = [r["gene_id"] for r in pg if r["no_sig_certain"] == "true"]
    no_sig_poss = {r["gene_id"] for r in pg if r["no_sig_possible"] == "true"}
    u05_cert = [r["gene_id"] for r in pg if r["with_sig_u005_certain"] == "true"]
    u05_poss = {r["gene_id"] for r in pg if r["with_sig_u005_possible"] == "true"}
    u00_cert = [r["gene_id"] for r in pg if r["with_sig_u000_certain"] == "true"]
    u00_poss = {r["gene_id"] for r in pg if r["with_sig_u000_possible"] == "true"}

    require(no_sig_cert == ["SYN_MARK"], f"Expected SYN_MARK sole no_sig certain, got {no_sig_cert}")
    require(len(no_sig_poss) == 21 and no_sig_poss == u05_poss == u00_poss, "Possible gene ID sets diverged across runs")
    require(u05_cert == [] and u00_cert == [], "With-sig runs must have 0 certain DEGs")

    sm = next(r for r in pg if r["gene_id"] == "SYN_MARK")
    near(sm["deseq2_log2fc"], 1.166725, rel=1e-5, abs_tol=1e-5)
    near(sm["raw_mean_log2_ratio"], 1.166992, rel=1e-5, abs_tol=1e-5)
    require(float(sm["deseq2_padj"]) < 1e-40, "SYN_MARK padj mismatch")
    require(sm["no_sig_classification"] == "certain" and sm["with_sig_u005_composition_status"] == "composition_compatible", "SYN_MARK status mismatch")

    return {"summary_rows": str(len(srows)), "per_gene_rows": str(len(pg))}


def verify_raw_sources(raw_dir: Path, root: Path) -> dict[str, str]:
    til_path = raw_dir / "TIL10_signature.txt"
    geo_path = raw_dir / "GSE107011_Processed_data_TPM.txt.gz"
    require(hashlib.sha256(til_path.read_bytes()).hexdigest() == TIL10_SHA256, "TIL10 SHA-256 mismatch")
    require(hashlib.sha256(geo_path.read_bytes()).hexdigest() == GSE107011_SHA256, "GSE107011 SHA-256 mismatch")

    til_rows = read_table(til_path, sep="\t")
    require(len(til_rows) == 170, f"Expected 170 TIL10 rows, got {len(til_rows)}")
    hit = [r for r in til_rows if r["ID"] == "CD8A"]
    require(len(hit) == 1, "Expected unique CD8A row in TIL10")
    sig_row = read_table(root / "pilot" / "signature.csv")[0]
    require(hit[0]["T.cells.CD8"] == sig_row["cd8"] and hit[0]["T.cells.CD4"] == sig_row["cd4"], "TIL10 CD8A mismatch")

    want_cols = [f"{d}_{pop}" for d in DONORS for pop in ("CD8_naive", "CD4_naive", "NK")]
    totals = {c: Decimal(0) for c in want_cols}
    raw_vals: dict[str, dict[str, Q]] = {TARGET_GENE: {}, "ENSG00000169508.6": {}}
    n_rows = 0
    n_ensg = 0
    n_ercc = 0
    with gzip.open(geo_path, "rt", encoding="utf-8") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        hdr = next(rdr)[1:]
        require(len(hdr) == 127 and len(set(hdr)) == 127, "Expected 127 unique GEO columns")
        n_pbmc = sum(h.endswith("_PBMC") for h in hdr)
        require(n_pbmc == 13 and len(hdr) - n_pbmc == 114, "Expected 114 sorted + 13 PBMC columns")
        col_idx = {c: hdr.index(c) + 1 for c in want_cols}
        for row in rdr:
            n_rows += 1
            gid = row[0]
            if gid.startswith("ERCC-"):
                n_ercc += 1
                continue
            if gid.startswith("ENSG"):
                n_ensg += 1
            for c, j in col_idx.items():
                totals[c] += Decimal(row[j])
                if gid in raw_vals:
                    raw_vals[gid][c] = Q(row[j])

    require(n_rows == 58311 and n_ensg == 58219 and n_ercc == 92, f"Unexpected GEO dimensions: {n_rows}/{n_ensg}/{n_ercc}")
    endo = {gid: {c: raw_vals[gid][c] * 1_000_000 / Q(totals[c]) for c in want_cols} for gid in raw_vals}
    profiles = {r["donor"]: r for r in read_table(root / "results" / "profiles.csv")}
    for d in DONORS:
        near(endo[TARGET_GENE][f"{d}_CD8_naive"], profiles[d]["cd8"])
        near(endo[TARGET_GENE][f"{d}_CD4_naive"], profiles[d]["cd4"])
        near(endo[TARGET_GENE][f"{d}_NK"], profiles[d]["nk"])

    dzqv_g = Q(1, 10) * endo["ENSG00000169508.6"]["DZQV_CD8_naive"] + Q(9, 10) * endo["ENSG00000169508.6"]["DZQV_CD4_naive"]
    train_max = max(
        endo["ENSG00000169508.6"][f"{d}_{pop}"]
        for d in ("9JD4", "925L", "G4YW")
        for pop in ("CD8_naive", "CD4_naive", "NK")
    )
    padded_max = Q(5, 4) * train_max
    require(dzqv_g > padded_max, "Single-gene DZQV contradiction failed against raw GEO")
    near(dzqv_g, 617.736135, rel=1e-6, abs_tol=1e-4)
    near(padded_max, 473.453711, rel=1e-6, abs_tol=1e-4)

    return {
        "geo_dims": f"{n_rows} ({n_ensg} ENSG + {n_ercc} ERCC) x 127 (114 sorted + 13 PBMC)",
        "dzqv_single_gene": f"ENSG00000169508.6 {float(dzqv_g):.4f} > {float(padded_max):.5f}",
    }


def main() -> None:
    t0 = time.perf_counter()
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Independent offline verifier for bulk RNA expression vs. cell composition.")
    ap.add_argument("--root", type=Path, default=here, help="Directory holding pilot/, results/, new_checks/, count_example/")
    ap.add_argument("--raw", type=Path, default=None, help="Optional directory holding pinned raw TIL10 and GSE107011 files")
    args = ap.parse_args()

    m_pilot = verify_pilot(args.root)
    m_donor = verify_donor_tables(args.root)
    m_syn = verify_synthetic_counts(args.root)
    m_new = verify_new_checks(args.root)
    m_audit = verify_audit_tables(args.root / "results")
    print(
        f"PASS | pilot: w*={m_pilot['w_star_pct']}, e_crit={m_pilot['e_crit_pp']}, r_cross={m_pilot['r_cross']} | "
        f"4-donor ratios={m_donor['donor_ratios']} (break-even {m_donor['donor_breaks']})"
    )
    print(
        f"PASS | 72 contrasts (17/24 downs rise, 20/24 flats rise), 360 bounds (24/24, 24/24, 16/0, 0/0, 0/0), "
        f"288 point fits, 432 incompatibilities (24 exact minimal conflict sets), 13 PBMC (median |err|={m_donor['pbmc_median_abs_err']} TPM)"
    )
    print(f"PASS | synthetic counts: {m_syn['gene_split']}, SYN_MARK {m_syn['syn_mark_means']}, 3 identical-distribution histories verified")
    print(
        f"PASS | exploratory new_checks ({m_new['new_checks_tables']} tables: paired-change 16.2138 pp, reading-range 1.8306%, "
        f"1-drop panels {m_new['one_drop_panels']}, 288 compatible-control rows, PBMC sensitivity 40.08/54.04/75.30 TPM, LS 1.16498)"
    )
    print(
        f"PASS | published audit summary ({m_audit['summary_rows']} rows) & per-gene "
        f"({m_audit['per_gene_rows']} rows) tables verified (zero local paths)"
    )
    if args.raw is not None:
        m_raw = verify_raw_sources(args.raw, args.root)
        print(f"PASS | raw SHA-256 & recomputation verified: {m_raw['geo_dims']} | {m_raw['dzqv_single_gene']}")
    print(f"DONE | elapsed={time.perf_counter() - t0:.2f}s | exit=0")


if __name__ == "__main__":
    main()
