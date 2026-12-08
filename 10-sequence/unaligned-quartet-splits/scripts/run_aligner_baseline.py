#!/usr/bin/env python3
"""Reproduce ClustalW 2.1, MUSCLE v5.3, and IQ-TREE 2.4.0 alignments & UFBoot splits on hero_ykr045c_unaligned.fa.

Requires `clustalw2`, `muscle` (v5.3+), and `iqtree2` on PATH (or pass --clustalw / --muscle / --iqtree2).
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def main() -> None:
    ap = argparse.ArgumentParser(description="Re-run ClustalW 2.1, MUSCLE v5.3, and IQ-TREE 2 on frozen yeast orthologs.")
    ap.add_argument("--fasta", type=Path, default=DATA_DIR / "hero_ykr045c_unaligned.fa")
    ap.add_argument("--clustalw", default="clustalw2")
    ap.add_argument("--muscle", default="muscle")
    ap.add_argument("--iqtree2", default="iqtree2")
    args = ap.parse_args()

    for exe in (args.clustalw, args.muscle, args.iqtree2):
        if shutil.which(exe) is None and not Path(exe).exists():
            raise SystemExit(f"Missing executable: {exe}. Install it or pass its explicit path.")

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        cw_fa = tdp / "clustalw.fa"
        m5_fa = tdp / "muscle5.fa"
        subprocess.run([args.clustalw, f"-INFILE={args.fasta}", f"-OUTFILE={cw_fa}", "-ALIGN", "-OUTPUT=FASTA", "-TYPE=DNA", "-QUIET"], check=True)
        subprocess.run([args.muscle, "-align", str(args.fasta), "-output", str(m5_fa)], check=True)

        for label, aln_fa in [("ClustalW 2.1", cw_fa), ("MUSCLE v5.3", m5_fa)]:
            for model in ("JC", "HKY+G", "GTR+G"):
                prefix = tdp / f"{label.split()[0]}_{model.replace('+', '_')}"
                subprocess.run(
                    [args.iqtree2, "-s", str(aln_fa), "-m", model, "-B", "1000", "-alrt", "1000",
                     "-pre", str(prefix), "-nt", "1", "--quiet", "--redo"],
                    check=True,
                )
                nwk = Path(f"{prefix}.treefile").read_text(encoding="utf-8").strip()
                print(f"{label:12s} | {model:5s} -> {nwk}")


if __name__ == "__main__":
    main()
