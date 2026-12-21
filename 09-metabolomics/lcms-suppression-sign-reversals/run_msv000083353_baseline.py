#!/usr/bin/env python3
"""Reproduce the MSV000083353 C18 baselines (Raw AUC, TIC, PQN, 0.5 uM Amitriptyline IS,
and sequential run-order IS drift regression — both all-3-replicate and clean-r2/r3)
alongside independent chromatographic shift checks (C18RTshift, C18polar) using Python 3 stdlib only."""

import csv
import math
import pathlib

COMP = pathlib.Path(__file__).resolve().parent
INP = COMP / "inputs"

# Exact sequential Bruker acquisition order for the 15 C18 NIST+Tomato vials (19402..19481)
RUN_ORDER = [
    ("50_50", 1, 19402), ("25_75", 1, 19412), ("100_0", 1, 19419), ("0_100", 1, 19427),
    ("25_75", 2, 19432), ("100_0", 2, 19439), ("50_50", 2, 19442), ("75_25", 1, 19450),
    ("25_75", 3, 19455), ("75_25", 2, 19459), ("100_0", 3, 19461), ("0_100", 2, 19465),
    ("75_25", 3, 19468), ("0_100", 3, 19475), ("50_50", 3, 19481),
]


def load_tsv(name):
    with open(INP / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def lfc(after, before):
    return math.log2(float(after) / float(before))


def ols_line(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    return slope, intercept, my


def main():
    c18 = {(r["species"], r["group"]): r for r in load_tsv("msv000083353_nist_tomato_c18.tsv")}
    orth = {(r["column"], r["species"], r["group"]): r for r in load_tsv("msv000083353_c18rtshift_check.tsv")}

    # Fit linear run-order sensitivity drift on log2(0.5 uM Amitriptyline IS) across the 15 sequential injections
    idx_map = {(g, rep): i for i, (g, rep, _) in enumerate(RUN_ORDER)}
    xs_all = [float(i) for i in range(len(RUN_ORDER))]
    ys_all = [math.log2(float(c18[("Amitriptyline_IS", g)][f"raw_r{rep}"])) for g, rep, _ in RUN_ORDER]
    s_all, b_all, m_all = ols_line(xs_all, ys_all)
    drift_all = {(g, rep): 2.0 ** (s_all * idx_map[(g, rep)] + b_all - m_all) for g, rep, _ in RUN_ORDER}

    clean_pts = [(float(i), ys_all[i]) for i, (g, rep, _) in enumerate(RUN_ORDER) if not (rep == 1 and g in ("100_0", "0_100"))]
    s_cln, b_cln, m_cln = ols_line([p[0] for p in clean_pts], [p[1] for p in clean_pts])
    drift_cln = {(g, rep): 2.0 ** (s_cln * idx_map[(g, rep)] + b_cln - m_cln) for g, rep, _ in RUN_ORDER}

    def drift_lfc(sp, gb, ga, clean_only=False):
        dmap = drift_cln if clean_only else drift_all
        reps_b = (2, 3) if (clean_only and gb in ("100_0", "0_100")) else (1, 2, 3)
        reps_a = (2, 3) if (clean_only and ga in ("100_0", "0_100")) else (1, 2, 3)
        mb = sum(float(c18[(sp, gb)][f"raw_r{r}"]) / dmap[(gb, r)] for r in reps_b) / len(reps_b)
        ma = sum(float(c18[(sp, ga)][f"raw_r{r}"]) / dmap[(ga, r)] for r in reps_a) / len(reps_a)
        return math.log2(ma / mb)

    print("=== MSV000083353 C18 BASELINES (ALL-3 / CLEAN r2,r3) vs. INDEPENDENT ORTHOGONAL CHROMATOGRAPHY ===")
    checks = [
        ("DG_18_3_18_3_pk2", "0_100", "25_75"),
        ("DG_18_3_18_3_pk1", "0_100", "25_75"),
        ("Rutin",            "0_100", "25_75"),
        ("Isoquercitrin",    "0_100", "25_75"),
        ("Feruloyltyramine", "0_100", "25_75"),
        ("Tomatidine",       "0_100", "25_75"),
        ("LysoPC_18_0",      "100_0", "75_25"),
        ("LysoPC_18_2",      "100_0", "75_25"),
        ("Bilirubin",        "100_0", "75_25"),
        ("Cholic_acid",      "100_0", "75_25"),
        ("Caffeine",         "100_0", "75_25"),
    ]
    hdr = (
        f"{'Species':18s} | {'Raw(3/cln)':>13s} | {'TIC(3/cln)':>13s} | {'PQN(3/cln)':>13s} | "
        f"{'IS(3/cln)':>13s} | {'Drift(3/cln)':>13s} | {'RTshift':>7s} | {'C18pol':>7s}"
    )
    print(hdr)
    print("-" * len(hdr))
    for sp, gb, ga in checks:
        rb, ra = c18[(sp, gb)], c18[(sp, ga)]
        raw3, rawc = lfc(ra["raw_mean"], rb["raw_mean"]), lfc(ra["raw_mean_clean"], rb["raw_mean_clean"])
        tic3, ticc = lfc(ra["tic_mean"], rb["tic_mean"]), lfc(ra["tic_mean_clean"], rb["tic_mean_clean"])
        pqn3, pqnc = lfc(ra["pqn_mean"], rb["pqn_mean"]), lfc(ra["pqn_mean_clean"], rb["pqn_mean_clean"])
        is3,  isc  = lfc(ra["is_mean"],  rb["is_mean"]),  lfc(ra["is_mean_clean"],  rb["is_mean_clean"])
        dr3,  drc  = drift_lfc(sp, gb, ga, False), drift_lfc(sp, gb, ga, True)
        rts = lfc(orth[("C18RTshift", sp, ga)]["raw_mean"], orth[("C18RTshift", sp, gb)]["raw_mean"])
        pol = lfc(orth[("C18polar", sp, ga)]["raw_mean"], orth[("C18polar", sp, gb)]["raw_mean"])
        print(
            f"{sp:18s} | {raw3:+.2f} / {rawc:+.2f} | {tic3:+.2f} / {ticc:+.2f} | {pqn3:+.2f} / {pqnc:+.2f} | "
            f"{is3:+.2f} / {isc:+.2f} | {dr3:+.2f} / {drc:+.2f} | {rts:+7.3f} | {pol:+7.3f}"
        )


if __name__ == "__main__":
    main()
