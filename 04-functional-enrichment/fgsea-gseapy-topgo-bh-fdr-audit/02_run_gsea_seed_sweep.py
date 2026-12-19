"""Reproduce the 50-seed GSEApy prerank sweep on airway (GSE52778) x MSigDB 2026.2.Hs C2:CP:PID.

Usage:
    python 02_run_gsea_seed_sweep.py --weight 0.0 --nperm 1000 --seeds 50
    python 02_run_gsea_seed_sweep.py --weight 1.0 --nperm 1000 --seeds 50
"""
from __future__ import annotations

import argparse
from pathlib import Path
import gseapy as gp
import pandas as pd
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parent
INP = ROOT / "inputs"


def load_pid_sets(gmt_path: Path, universe: set[str]) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    for line in gmt_path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        genes = sorted(set(parts[2:]) & universe)
        if 15 <= len(genes) <= 500:
            sets[parts[0]] = genes
    return sets


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--weight", type=float, default=0.0, help="GSEA weight exponent (0.0 matched, 1.0 default)")
    parser.add_argument("--nperm", type=int, default=1000, help="Permutations per seed")
    parser.add_argument("--seeds", type=int, default=50, help="Number of seeds (1..seeds)")
    parser.add_argument("--threads", type=int, default=8, help="Worker threads for GSEApy")
    parser.add_argument("--out", type=Path, default=None, help="Optional CSV path for per-seed output")
    args = parser.parse_args()

    rk = pd.read_csv(INP / "airway_1to1_ranked.tsv", sep="\t")
    rnk = rk[["symbol", "stat"]].copy()
    rnk["stat"] = rnk["stat"].astype(float)
    pid_sets = load_pid_sets(INP / "c2.cp.pid.v2026.2.Hs.symbols.gmt", set(rnk["symbol"]))
    print(f"GSEApy {gp.__version__} | M={len(pid_sets)} PID sets | weight={args.weight} | nperm={args.nperm} | seeds=1..{args.seeds}")

    rows = []
    for seed in range(1, args.seeds + 1):
        res = gp.prerank(
            rnk=rnk,
            gene_sets=pid_sets,
            min_size=15,
            max_size=500,
            permutation_num=args.nperm,
            weight=args.weight,
            seed=seed,
            threads=args.threads,
            outdir=None,
            verbose=False,
        )
        df = res.res2d.copy()
        df["bh_padj"] = false_discovery_control(df["NOM p-val"].astype(float).to_numpy(), method="bh")
        for _, r in df.iterrows():
            rows.append({
                "seed": seed,
                "pathway_id": str(r["Term"]),
                "es": float(r["ES"]),
                "nes": float(r["NES"]),
                "pval": float(r["NOM p-val"]),
                "fdr": float(r["FDR q-val"]),
                "bh_padj": float(r["bh_padj"]),
            })

    out_df = pd.DataFrame(rows)
    if args.out is not None:
        out_df.to_csv(args.out, index=False)

    for col, label in [("fdr", "GSEApy FDR q-val <= 0.05"), ("bh_padj", "BH(NOM p-val) <= 0.05")]:
        piv = out_df.pivot(index="pathway_id", columns="seed", values=col)
        cnt = (piv <= 0.05).sum(axis=1)
        always = int((cnt == args.seeds).sum())
        flips = int(((cnt > 0) & (cnt < args.seeds)).sum())
        never = int((cnt == 0).sum())
        print(f"  {label:28s}: always={always:3d} | seed-flips={flips:3d} | never={never:3d}")


if __name__ == "__main__":
    main()
