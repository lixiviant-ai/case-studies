#!/usr/bin/env python3
"""Generate the minimal synthetic 24-cassette recorder-design benchmark referenced in Section 4.

Clearly labeled SYNTHETIC benchmark (not biological KP-Tracer data):
- 12 cells across 24 three-target cassettes (r1, r2, r3)
- 50% of clade-marking cassettes carry physical r1-r2 spanning excisions (12 of 24)
- Zero homoplasy collisions across disjoint clades, with intact [None] outgroups

This minimal fixture demonstrates the assay-design threshold: when 24 independent cassettes
avoid homoplasy collisions, physical cassette auditing (`phylo.cassette.raw`) resolves
all 10 subset-level clades cleanly even when half the cassettes undergo spanning excisions.

Usage:
  python generate_synthetic_24cassette_benchmark.py > results/synthetic_24cassette_benchmark.tsv
"""
from __future__ import annotations

import sys


def generate_tsv() -> str:
    cells = [f"cell_{i:02d}" for i in range(12)]
    cassettes = [f"intBC_{k:02d}" for k in range(24)]
    lines = ["cellBC\tintBC\tr1\tr2\tr3"]
    for ci, cell in enumerate(cells):
        for ki, ib in enumerate(cassettes):
            r1, r2, r3 = "CGCCG[None]AAATG", "GATAT[None]CTCTG", "AATTC[None]CGGAG"
            if ci in (0, 1, 2, 3):
                if ki % 2 == 0:
                    exc = "CCGAA[113:54D]CTCTG"
                    r1, r2 = exc, exc
                else:
                    r1 = "CGCCG[111:2D]AAATG"
            if ci in (0, 1):
                r3 = "AATTC[220:1I]GGCGGA"
            elif ci in (4, 5, 6, 7):
                r2 = "GATAT[167:3D]CTCTG"
            lines.append(f"{cell}\t{ib}\t{r1}\t{r2}\t{r3}")
    return "\n".join(lines) + "\n"


def main() -> int:
    sys.stdout.write(generate_tsv())
    return 0


if __name__ == "__main__":
    sys.exit(main())
