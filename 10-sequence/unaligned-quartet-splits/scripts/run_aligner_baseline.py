#!/usr/bin/env python3
"""Reproduce MUSCLE v5.3, MAFFT v7.526, optional ClustalW 2.1, and IQ-TREE 3.1.4 splits on frozen yeast orthologs.

Reads unaligned 4-taxon DNA directly from ../verifier_inputs/quartet_sequences_and_alignments.json.
Requires `muscle` (v5.3+), `mafft` (v7.526+), and `iqtree3` (v3.1.4+) on PATH (or explicit paths).
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "verifier_inputs"
BUNDLE_PATH = DATA_DIR / "quartet_sequences_and_alignments.json"


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Re-run MUSCLE v5.3, MAFFT v7.526, optional ClustalW 2.1, and IQ-TREE 3.1.4 on frozen yeast orthologs."
    )
    ap.add_argument(
        "--record",
        default="hero_ykr045c_unaligned.fa",
        choices=["hero_ykr045c_unaligned.fa", "control_yer046w_unaligned.fa"],
        help="Embedded unaligned record key in quartet_sequences_and_alignments.json",
    )
    ap.add_argument("--muscle", default="muscle")
    ap.add_argument("--mafft", default="mafft")
    ap.add_argument("--clustalw", default=None, help="Optional path to clustalw2 binary")
    ap.add_argument("--iqtree3", default="iqtree3")
    ap.add_argument("--seed", default="20261220")
    args = ap.parse_args()

    for exe in (args.muscle, args.mafft, args.iqtree3):
        if shutil.which(exe) is None and not Path(exe).exists():
            raise SystemExit(f"Missing executable: {exe}. Install it or pass its explicit path.")

    bundle = json.loads(BUNDLE_PATH.read_text(encoding="utf-8"))
    raw_fasta = bundle["files"][args.record]["fasta_utf8"]

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        in_fa = tdp / "unaligned.fa"
        in_fa.write_text(raw_fasta, encoding="utf-8")

        alns: list[tuple[str, Path]] = []
        if args.clustalw:
            cw_fa = tdp / "clustalw.fa"
            subprocess.run(
                [args.clustalw, f"-INFILE={in_fa}", f"-OUTFILE={cw_fa}", "-ALIGN", "-OUTPUT=FASTA", "-TYPE=DNA", "-QUIET"],
                check=True,
            )
            alns.append(("ClustalW 2.1", cw_fa))

        m5_fa = tdp / "muscle5.fa"
        subprocess.run([args.muscle, "-align", str(in_fa), "-output", str(m5_fa)], check=True)
        alns.append(("MUSCLE v5.3", m5_fa))

        mafft_fa = tdp / "mafft_auto.fa"
        proc = subprocess.run([args.mafft, "--auto", str(in_fa)], check=True, capture_output=True, text=True)
        mafft_fa.write_text(proc.stdout, encoding="utf-8")
        alns.append(("MAFFT v7.526 (--auto)", mafft_fa))

        for label, aln_fa in alns:
            for model in ("MFP", "JC", "HKY+G", "GTR+G"):
                prefix = tdp / f"{label.split()[0]}_{model.replace('+', '_')}"
                subprocess.run(
                    [
                        args.iqtree3,
                        "-s", str(aln_fa),
                        "-m", model,
                        "-B", "1000",
                        "-alrt", "1000",
                        "--seed", str(args.seed),
                        "-pre", str(prefix),
                        "-T", "1",
                        "--quiet",
                        "--redo",
                    ],
                    check=True,
                )
                nwk = Path(f"{prefix}.treefile").read_text(encoding="utf-8").strip()
                print(f"{label:22s} | {model:5s} -> {nwk}")


if __name__ == "__main__":
    main()
