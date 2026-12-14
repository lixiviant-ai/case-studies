#!/usr/bin/env python3
"""Reproduce the exact Startle 1.0 and Cassiopeia 2.1.0 baseline trees on matched
complete-observation KP-Tracer matrices.

Pinned upstream software versions used in the study:
  - Startle 1.0 (C++17, raphael-group/startle commit e247f346cd0e1fcfbc49df74b2a6533be2dd5915)
  - Cassiopeia 2.1.0 (YosefLab/Cassiopeia commit 1ee5959eb9d3f8d4d26e2af5678234493bf54d6d)

Usage (after running fetch_and_prepare.py, or directly on outputs/*_complete_profiles.csv):
  python run_baselines.py --matrix outputs/3732_Lkb1_T1_complete_profiles.csv --startle-bin /path/to/startle --out-dir ./baseline_out
"""
import argparse
import csv
import pickle
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


def load_profile_csv(path: Path):
    df = pd.read_csv(path, index_col=0)
    return df


def write_startle_csv(df: pd.DataFrame, out_csv: Path):
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([""] + list(df.columns))
        for idx, row in df.iterrows():
            w.writerow([idx] + [int(x) for x in row.values])


def write_priors_csv(df: pd.DataFrame, out_csv: Path, priors_pkl: Path | None = None):
    pri = None
    if priors_pkl is not None and priors_pkl.exists():
        with open(priors_pkl, "rb") as f:
            pri = pickle.load(f)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["character", "state", "probability"])
        for j, site in enumerate(df.columns):
            states = sorted({int(x) for x in df[site].values if int(x) > 0})
            d = pri.get(j, pri.get(site, {})) if pri is not None else {}
            for st in states:
                val = d.get(st, d.get(str(st), 1.0 / max(1, len(states))))
                w.writerow([site, st, f"{float(val):.10g}"])


def run_startle(startle_bin: str, csv_path: Path, pri_path: Path, seed_path: Path, out_prefix: Path, seed: int, unweighted: bool):
    cmd = [startle_bin, "large", str(csv_path), str(pri_path), str(seed_path),
           "--output", str(out_prefix), "--random-seed", str(seed), "--threads", "1"]
    if unweighted:
        cmd.append("--unweighted")
    subprocess.run(cmd, check=True)
    return Path(f"{out_prefix}_tree.newick").read_text(encoding="utf-8").strip()


def build_nj_seed(df: pd.DataFrame, out_nwk: Path):
    import cassiopeia as cas
    tree_nj = cas.data.CassiopeiaTree(character_matrix=df.copy(), missing_state_indicator=-1)
    cas.solver.NeighborJoiningSolver(add_root=True).solve(tree_nj)
    out_nwk.write_text(tree_nj.get_newick(), encoding="utf-8")


def run_cassiopeia(df: pd.DataFrame, priors_pkl: Path | None = None):
    import cassiopeia as cas

    out = {}
    tree_vg = cas.data.CassiopeiaTree(character_matrix=df.copy())
    cas.solver.VanillaGreedySolver().solve(tree_vg)
    out["cassiopeia_vg"] = tree_vg.get_newick()

    tree_mc = cas.data.CassiopeiaTree(character_matrix=df.copy())
    cas.solver.MaxCutGreedySolver().solve(tree_mc)
    out["cassiopeia_maxcut"] = tree_mc.get_newick()

    if priors_pkl is not None and priors_pkl.exists():
        with open(priors_pkl, "rb") as f:
            raw_pri = pickle.load(f)
        pri_clean = {int(k): {int(sk): float(sv) for sk, sv in v.items()} for k, v in raw_pri.items()}
        tree_vgp = cas.data.CassiopeiaTree(character_matrix=df.copy(), priors=pri_clean)
        cas.solver.VanillaGreedySolver().solve(tree_vgp)
        out["cassiopeia_vg_priors"] = tree_vgp.get_newick()
    return out


def main():
    ap = argparse.ArgumentParser(description="Run Startle 1.0 and Cassiopeia 2.1.0 baselines on a complete-profile CSV.")
    ap.add_argument("--matrix", type=Path, required=True)
    ap.add_argument("--priors-pkl", type=Path, default=None)
    ap.add_argument("--startle-bin", type=str, default="startle")
    ap.add_argument("--out-dir", type=Path, default=Path("baseline_out"))
    args = ap.parse_args()

    df = load_profile_csv(args.matrix)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    stem = args.matrix.stem.replace("_complete_profiles", "")

    with tempfile.TemporaryDirectory() as td_str:
        td = Path(td_str)
        st_csv = td / f"{stem}_startle.csv"
        pri_csv = td / f"{stem}_priors.csv"
        seed_nwk = td / f"{stem}_nj_seed.nwk"
        write_startle_csv(df, st_csv)
        write_priors_csv(df, pri_csv, args.priors_pkl)
        build_nj_seed(df, seed_nwk)

        for label, seed, unw in [
            ("startle_unweighted_seed42", 42, True),
            ("startle_unweighted_seed7", 7, True),
        ]:
            nwk = run_startle(args.startle_bin, st_csv, pri_csv, seed_nwk, td / label, seed, unw)
            (args.out_dir / f"{stem}_{label}.nwk").write_text(nwk + "\n", encoding="utf-8")
            print(f"[OK] Wrote {stem}_{label}.nwk")

        if args.priors_pkl is not None and args.priors_pkl.exists():
            nwk_p = run_startle(args.startle_bin, st_csv, pri_csv, seed_nwk, td / "startle_pri", 42, False)
            (args.out_dir / f"{stem}_startle_prior_weighted.nwk").write_text(nwk_p + "\n", encoding="utf-8")
            print(f"[OK] Wrote {stem}_startle_prior_weighted.nwk")

    for name, nwk in run_cassiopeia(df, args.priors_pkl).items():
        (args.out_dir / f"{stem}_{name}.nwk").write_text(nwk + "\n", encoding="utf-8")
        print(f"[OK] Wrote {stem}_{name}.nwk")


if __name__ == "__main__":
    main()
