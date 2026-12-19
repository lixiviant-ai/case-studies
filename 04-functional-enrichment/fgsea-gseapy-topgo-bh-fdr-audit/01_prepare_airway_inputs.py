"""Verify the frozen airway (GSE52778), MSigDB 2026.2.Hs C2:CP:PID, and GO:CC inputs.

Inputs were generated from Himes et al. (2014) Bioconductor `airway` counts via
DESeq2 1.52.0 (~ cell + dex) restricted to 1-to-1 Ensembl-to-HGNC symbols in
org.Hs.eg.db 3.24.6 (matching Part 1 of the Airway Audit Series).
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
INP = ROOT / "inputs"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    rk = pd.read_csv(INP / "airway_1to1_ranked.tsv", sep="\t")
    univ = set(rk["symbol"])
    degs = set(rk.loc[rk["padj"] < 0.05, "symbol"])
    n_ties = int(rk["stat"].duplicated().sum())

    pid_sets: dict[str, list[str]] = {}
    for line in (INP / "c2.cp.pid.v2026.2.Hs.symbols.gmt").read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        genes = sorted(set(parts[2:]) & univ)
        if 15 <= len(genes) <= 500:
            pid_sets[parts[0]] = genes

    go_univ = [s for s in (INP / "go_cc_universe.txt").read_text(encoding="utf-8").splitlines() if s]
    go_query = [s for s in (INP / "go_cc_query_deg05.txt").read_text(encoding="utf-8").splitlines() if s]
    go_terms = pd.read_csv(INP / "go_cc_10_200_terms.tsv", sep="\t")
    go_edges = pd.read_csv(INP / "go_cc_10_200_edges.tsv", sep="\t")

    print("=== Frozen Airway Input Summary ===")
    print(f"Ranked 1-to-1 HGNC genes : {len(rk):,} (Wald stat ties: {n_ties})")
    print(f"DEGs (DESeq2 padj < 0.05): {len(degs):,}")
    print(f"MSigDB 2026.2.Hs PID sets: {len(pid_sets):,} (size 15..500 in universe)")
    print(f"GO:CC annotated universe : {len(go_univ):,} ({len(go_query):,} DEGs)")
    print(f"GO:CC terms (10..200)    : {len(go_terms):,} ({len(go_edges):,} child->parent edges)")
    print("\n=== Input SHA-256 Digests ===")
    for p in sorted(INP.iterdir()):
        if p.is_file():
            print(f"  {p.name:36s} {sha256_file(p)}")


if __name__ == "__main__":
    main()
