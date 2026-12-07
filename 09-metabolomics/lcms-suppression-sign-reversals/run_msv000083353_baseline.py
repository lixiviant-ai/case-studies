#!/usr/bin/env python3
"""Reproduce the MSV000083353 triple-baseline (Raw AUC, TIC, PQN, 0.5 uM Amitriptyline IS —
both all-3-replicate and clean-r2/r3) and held-out chromatographic shift checks (C18RTshift,
C18polar) using Python 3 stdlib only."""

import csv
import math
import pathlib

COMP = pathlib.Path(__file__).resolve().parent
INP = COMP / "inputs"


def load_tsv(name):
    with open(INP / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def lfc(after, before):
    return math.log2(float(after) / float(before))


def main():
    c18 = {(r["species"], r["group"]): r for r in load_tsv("msv000083353_nist_tomato_c18.tsv")}
    ho = {(r["column"], r["species"], r["group"]): r for r in load_tsv("msv000083353_c18rtshift_check.tsv")}

    print("=== MSV000083353 C18 TRIPLE BASELINE (ALL-3 / CLEAN r2,r3) vs. HOLDOUT CHROMATOGRAPHY ===")
    checks = [
        ("DG_18_3_18_3_pk2", "0_100", "25_75"),
        ("DG_18_3_18_3_pk1", "0_100", "25_75"),
        ("Rutin",            "0_100", "25_75"),
        ("Isoquercitrin",    "0_100", "25_75"),
        ("Feruloyltyramine", "0_100", "25_75"),
        ("Tomatidine",       "0_100", "25_75"),
        ("LysoPC_18_0",      "100_0", "75_25"),
        ("LysoPC_18_2",      "100_0", "75_25"),
    ]
    hdr = f"{'Species':18s} | {'Raw(3/cln)':>13s} | {'TIC(3/cln)':>13s} | {'PQN(3/cln)':>13s} | {'IS(3/cln)':>13s} | {'RTshift':>7s} | {'C18pol':>7s}"
    print(hdr)
    print("-" * len(hdr))
    for sp, gb, ga in checks:
        rb, ra = c18[(sp, gb)], c18[(sp, ga)]
        raw3, rawc = lfc(ra["raw_mean"], rb["raw_mean"]), lfc(ra["raw_mean_clean"], rb["raw_mean_clean"])
        tic3, ticc = lfc(ra["tic_mean"], rb["tic_mean"]), lfc(ra["tic_mean_clean"], rb["tic_mean_clean"])
        pqn3, pqnc = lfc(ra["pqn_mean"], rb["pqn_mean"]), lfc(ra["pqn_mean_clean"], rb["pqn_mean_clean"])
        is3,  isc  = lfc(ra["is_mean"],  rb["is_mean"]),  lfc(ra["is_mean_clean"],  rb["is_mean_clean"])
        rts = lfc(ho[("C18RTshift", sp, ga)]["raw_mean"], ho[("C18RTshift", sp, gb)]["raw_mean"])
        pol = lfc(ho[("C18polar", sp, ga)]["raw_mean"], ho[("C18polar", sp, gb)]["raw_mean"])
        print(f"{sp:18s} | {raw3:+.2f} / {rawc:+.2f} | {tic3:+.2f} / {ticc:+.2f} | {pqn3:+.2f} / {pqnc:+.2f} | {is3:+.2f} / {isc:+.2f} | {rts:+7.3f} | {pol:+7.3f}")


if __name__ == "__main__":
    main()
