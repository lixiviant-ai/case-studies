#!/usr/bin/env python3
"""Reproduce baseline comparisons on fetched public archives (HGSOC + longitudinal B-ALL).

Requires:
  - Public data fetched via `bash fetch_public_data.sh ./raw_public_data`
  - Python packages: numpy, pandas
  - Optional: `pyclone-vi` (v0.2.0+) on PATH for fresh PyClone-VI clustering runs

Usage:
  python3 run_baseline.py --data-dir ./raw_public_data/extracted
"""
import argparse
import json
import shutil
import subprocess
import tarfile
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd


def adjusted_rand_index(labels_true, labels_pred):
    classes = {c: i for i, c in enumerate(sorted(set(labels_true)))}
    clusters = {k: j for j, k in enumerate(sorted(set(labels_pred)))}
    mat = np.zeros((len(classes), len(clusters)), dtype=np.int64)
    for t, p in zip(labels_true, labels_pred):
        mat[classes[t], clusters[p]] += 1
    comb2 = lambda x: x * (x - 1) // 2
    sc = int(np.sum(comb2(mat.sum(axis=1))))
    sk = int(np.sum(comb2(mat.sum(axis=0))))
    s = int(np.sum(comb2(mat)))
    tot = comb2(len(labels_true))
    if tot == 0:
        return 0.0
    exp = (sc * sk) / tot
    den = 0.5 * (sc + sk) - exp
    return 1.0 if den == 0 else float((s - exp) / den)


def ensure_nested_hgsoc_extracted(hgsoc_root: Path):
    for nested in sorted(hgsoc_root.glob("*.tar.gz")):
        stem = nested.name[:-len(".tar.gz")]
        target = hgsoc_root / stem
        if not (target / "data_archive").is_dir():
            target.mkdir(parents=True, exist_ok=True)
            with tarfile.open(nested, "r:gz") as tf:
                tf.extractall(target)


def build_tree_lookup(tree_dict):
    s2n = {s: str(nd["id"]) for nd in tree_dict["nodes"] for s in (nd.get("snvs") or [])}
    par = {str(e["child"]): str(e["parent"]) for e in (tree_dict.get("edges") or [])}
    cache = {}

    def anc(u):
        if u not in cache:
            a, cur = set(), u
            while cur in par:
                cur = par[cur]
                a.add(cur)
            cache[u] = a
        return cache[u]

    return s2n, anc


def pair_majority(tree_dict, snvs_a, snvs_b):
    s2n, anc = build_tree_lookup(tree_dict)
    ca = Counter(s2n[s] for s in snvs_a if s in s2n)
    cb = Counter(s2n[s] for s in snvs_b if s in s2n)
    cnt = Counter()
    tot = 0
    for u, nu in ca.items():
        for v, nv in cb.items():
            w = nu * nv
            tot += w
            if u == v:
                cnt["CO_CLUSTERED"] += w
            elif u in anc(v) or v in anc(u):
                cnt["ANC_DESC"] += w
            else:
                cnt["BRANCHING"] += w
    if tot == 0:
        return "MISSING", 0.0
    top, tw = cnt.most_common(1)[0]
    return top, tw / tot


def audit_hgsoc_tools(hgsoc_root: Path):
    ensure_nested_hgsoc_extracted(hgsoc_root)
    tools = [
        ("CONIPHER", "conipher"),
        ("Pairtree", "pairtree"),
        ("Orchard", "orchard"),
        ("PhyClone", "phyclone_outliers"),
    ]
    for mode in ("wgs_t", "wgs"):
        correct = Counter()
        total = Counter()
        disagree = 0
        n_pairs = 0
        for pat in ("p2", "p3", "p9"):
            root = hgsoc_root / f"{pat}_{mode}" / "data_archive" / pat
            gt_d = json.loads((root / "ground_truth" / "tree.json").read_text(encoding="utf-8"))
            t_jsons = {
                lbl: json.loads((root / "program_outputs" / fld / "tree.json").read_text(encoding="utf-8"))
                for lbl, fld in tools
            }
            gt_nodes = {str(nd["id"]): nd.get("snvs") or [] for nd in gt_d["nodes"] if nd.get("snvs")}
            gnames = sorted(gt_nodes.keys())
            _, gt_anc = build_tree_lookup(gt_d)
            for i in range(len(gnames)):
                for j in range(i + 1, len(gnames)):
                    a, b = gnames[i], gnames[j]
                    gt_rel = "ANC_DESC" if (a in gt_anc(b) or b in gt_anc(a)) else "BRANCHING"
                    calls = set()
                    for lbl, _ in tools:
                        rel, _ = pair_majority(t_jsons[lbl], gt_nodes[a], gt_nodes[b])
                        calls.add(rel)
                        total[lbl] += 1
                        if rel == gt_rel:
                            correct[lbl] += 1
                    n_pairs += 1
                    if len(calls) > 1:
                        disagree += 1
        print(
            f"\n[HGSOC {mode}] {n_pairs} ground-truth clone pairs | "
            f"tools disagree on {disagree}/{n_pairs} ({100 * disagree / n_pairs:.1f}%)"
        )
        for lbl, _ in tools:
            print(f"  {lbl:10s}: {correct[lbl]:2d}/{total[lbl]:2d} ({100 * correct[lbl] / total[lbl]:.1f}%)")


def audit_ball_cohort(ball_root: Path):
    ssm_files = sorted(ball_root.rglob("*.ssm"))
    pats_tied = 0
    tot_lin_e, tot_lin_t = 0, 0
    tot_br_p, tot_br_t = 0, 0
    for ssm_path in ssm_files:
        pid = ssm_path.stem
        base = ssm_path.parent
        params = json.loads((base / f"{pid}.params.json").read_text(encoding="utf-8"))
        all_s = params["samples"]
        pt_idx = [i for i, s in enumerate(all_s) if "xeno" not in s.lower()]
        df_ssm = pd.read_csv(ssm_path, sep="\t")
        smap = {}
        for _, r in df_ssm.iterrows():
            v = [int(x) for x in str(r["var_reads"]).split(",")]
            t = [int(x) for x in str(r["total_reads"]).split(",")]
            om = [float(x) for x in str(r["var_read_prob"]).split(",")]
            smap[r["id"]] = ([v[i] for i in pt_idx], [t[i] for i in pt_idx], [om[i] for i in pt_idx])
        cl_phi = {0: [1.0] * len(pt_idx)}
        for ci, mids in enumerate(params["clusters"], start=1):
            phis = []
            for si in range(len(pt_idx)):
                sv = sum(smap[m][0][si] for m in mids)
                st = sum(smap[m][1][si] for m in mids)
                om = float(np.mean([smap[m][2][si] for m in mids]))
                phis.append(min(1.0, (sv / st) / om) if st > 0 and om > 0 else 0.0)
            cl_phi[ci] = phis
        z = np.load(base / f"{pid}.results.npz", allow_pickle=True)
        struct = z["struct"]
        parents = [int(x) for x in (struct[0] if struct.ndim == 2 else struct)]
        lin_t, br_t = 0, 0
        for ci in range(1, len(parents) + 1):
            par = parents[ci - 1]
            if par == 0 or max(cl_phi[ci]) < 0.05 or max(cl_phi[par]) < 0.05:
                continue
            tot_lin_e += 1
            gp = parents[par - 1]
            if max(cl_phi[par][s] + cl_phi[ci][s] - cl_phi[gp][s] for s in range(len(pt_idx))) <= 0.0:
                lin_t += 1
                tot_lin_t += 1
        by_par = defaultdict(list)
        for ci in range(1, len(parents) + 1):
            by_par[parents[ci - 1]].append(ci)
        for _, kids in by_par.items():
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    a, b = kids[i], kids[j]
                    if max(cl_phi[a]) < 0.05 or max(cl_phi[b]) < 0.05:
                        continue
                    tot_br_p += 1
                    if (
                        all(cl_phi[a][s] >= cl_phi[b][s] for s in range(len(pt_idx)))
                        or all(cl_phi[b][s] >= cl_phi[a][s] for s in range(len(pt_idx)))
                    ):
                        br_t += 1
                        tot_br_t += 1
        if lin_t + br_t > 0:
            pats_tied += 1
    print(f"\n[Longitudinal B-ALL] {pats_tied}/{len(ssm_files)} patients have >=1 exact linear<->branching bulk tie")
    print(f"  True linear edges also compatible with branching: {tot_lin_t}/{tot_lin_e}")
    print(f"  True branching sibling pairs also compatible with linear nesting: {tot_br_t}/{tot_br_p}")


def run_pyclone_vi_hgsoc(hgsoc_root: Path):
    exe = shutil.which("pyclone-vi")
    if not exe:
        print(
            "\n[PyClone-VI] `pyclone-vi` not found on PATH; skipping fresh PyClone-VI refit "
            "(pre-computed default vs. beta-binomial table in summary_tables/pyclone_vi_default_vs_recommended.csv)."
        )
        return
    cols = ["mutation_id", "sample_id", "ref_counts", "alt_counts", "major_cn", "minor_cn", "normal_cn", "tumour_content"]
    modes = [
        ("cli_default_binomial", ["-c", "10", "-d", "binomial", "-r", "1", "--seed", "42"]),
        ("recommended_beta_binomial", ["-c", "15", "-d", "beta-binomial", "-r", "10", "--seed", "42"]),
    ]
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        for pat in ("p2", "p3", "p9"):
            df_in = pd.read_csv(hgsoc_root / f"{pat}_wgs_t/data_archive/{pat}/ground_truth/data.tsv", sep="\t")
            in_p = td / f"{pat}.tsv"
            df_in[cols].to_csv(in_p, sep="\t", index=False)
            for label, flags in modes:
                h5_p = td / f"{pat}_{label}.h5"
                out_p = td / f"{pat}_{label}_out.tsv"
                subprocess.run([exe, "fit", "-i", str(in_p), "-o", str(h5_p)] + flags, check=True)
                subprocess.run([exe, "write-results-file", "-i", str(h5_p), "-o", str(out_p)], check=True)
                df_res = pd.read_csv(out_p, sep="\t")
                gt = df_in.drop_duplicates("mutation_id").set_index("mutation_id")["cluster_id"].to_dict()
                pr = df_res.drop_duplicates("mutation_id").set_index("mutation_id")["cluster_id"].to_dict()
                mids = sorted(set(gt) & set(pr))
                ari = adjusted_rand_index([str(gt[m]) for m in mids], [int(pr[m]) for m in mids])
                print(
                    f"[PyClone-VI {label}] HGSOC {pat}_wgs_t: "
                    f"{len(set(gt.values()))} GT clones -> {len(set(pr.values()))} clusters, ARI={ari:.4f}"
                )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help="Path to extracted public archives directory containing hgsoc/ and ball/",
    )
    args = ap.parse_args()
    audit_hgsoc_tools(args.data_dir / "hgsoc")
    audit_ball_cohort(args.data_dir / "ball")
    run_pyclone_vi_hgsoc(args.data_dir / "hgsoc")


if __name__ == "__main__":
    main()
