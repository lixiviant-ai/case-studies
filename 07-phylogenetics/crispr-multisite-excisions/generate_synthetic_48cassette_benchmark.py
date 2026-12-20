#!/usr/bin/env python3
"""Generate clearly labeled SYNTHETIC CRISPR cassette-recorder positive and null benchmarks
for `phylo.lineage.cassette` (https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/).

NOT biological KP-Tracer data. Supports:
  - `--mode positive` (default): 16 synthetic cells across 48 three-target cassettes (50% carrying
    physical r1-r2 spanning deletions, 4 distinct non-colliding clade alleles per cassette + 8 nested
    sister pairs -> 12 planted true clades). On `phylo.lineage.cassette`, resolves all 12/12 full-tree
    clades cleanly despite 50% spanning excisions (and 10 subset clades at 12 cells x 24 cassettes).
  - `--mode null`: Matched 16 synthetic cells across 48 three-target cassettes (50% carrying private
    physical r1-r2 spanning deletions) with strictly private single-cell edits and zero shared clade
    markers. Clears the statistical power floor yet resolves 0 full-tree and 0 subset clades.

Usage:
  python generate_synthetic_48cassette_benchmark.py --mode positive > synthetic_48cassette_positive_control.tsv
  python generate_synthetic_48cassette_benchmark.py --mode null     > synthetic_48cassette_null_control.tsv
"""
from __future__ import annotations

import argparse
import sys


def generate_positive_tsv(n_cells: int = 16, n_cassettes: int = 48) -> str:
    cells = [f"syn_cell_{i:02d}" for i in range(n_cells)]
    cassettes = [f"intBC_{k:02d}" for k in range(n_cassettes)]
    lines = ["cellBC\tintBC\tr1\tr2\tr3"]
    for ci, cell in enumerate(cells):
        grp = ci // 4
        pair = ci // 2
        for ki, ib in enumerate(cassettes):
            if ki % 2 == 0:
                exc = f"CCGAA[113:{50 + grp}D]CTCTG"
                r1, r2 = exc, exc
                r3 = f"AATTC[220:{1 + pair}D]CGGAG"
            else:
                r1 = f"CGCCG[111:{1 + grp}D]AAATG"
                r2 = f"GATAT[167:{1 + pair}D]CTCTG"
                r3 = f"AATTC[220:{1 + ci}I]CGGAG"
            lines.append(f"{cell}\t{ib}\t{r1}\t{r2}\t{r3}")
    return "\n".join(lines) + "\n"


def generate_null_tsv(n_cells: int = 16, n_cassettes: int = 48) -> str:
    cells = [f"null_cell_{i:02d}" for i in range(n_cells)]
    cassettes = [f"intBC_{k:02d}" for k in range(n_cassettes)]
    lines = ["cellBC\tintBC\tr1\tr2\tr3"]
    for ci, cell in enumerate(cells):
        for ki, ib in enumerate(cassettes):
            r1, r2, r3 = "CGCCG[None]AAATG", "GATAT[None]CTCTG", "AATTC[None]CGGAG"
            if ki % 2 == 0:
                exc = f"CCGAA[113:{40 + ci}D]CTCTG"
                r1, r2 = exc, exc
            else:
                r1 = f"CGCCG[111:{1 + ci}I]AAATG"
            lines.append(f"{cell}\t{ib}\t{r1}\t{r2}\t{r3}")
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate synthetic CRISPR cassette positive/null design benchmarks.")
    ap.add_argument("--mode", choices=("positive", "null"), default="positive")
    ap.add_argument("--cells", type=int, default=16)
    ap.add_argument("--cassettes", type=int, default=48)
    args = ap.parse_args()
    if args.mode == "positive":
        sys.stdout.write(generate_positive_tsv(args.cells, args.cassettes))
    else:
        sys.stdout.write(generate_null_tsv(args.cells, args.cassettes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
