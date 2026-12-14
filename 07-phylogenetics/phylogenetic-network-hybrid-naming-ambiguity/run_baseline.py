#!/usr/bin/env python3
"""Reproduces open-source baseline analyses on the CC0-1.0 Heliconius melpomene dataset
(Edelman et al., Science 2019; Dryad 10.5061/dryad.b7bj832 / Zenodo 5039535):

  1. HyDe v1.0.2 (`phyde`): all 60 ordered triplets across Autosomes (10.35M bp) & Z chr21 (580K bp).
  2. Squirrel v2.0.1 (`physquirrel`): Level-1 network reconstruction across taxon subsets and site strides
     on Autosomes vs. Z chromosome chr21.
  3. Patterson ABBA-BABA with leave-one-locus-out block-jackknife (3,025 autosomal vs. 178 Z loci).
  4. Exact 50 kb sliding-window quartet concordance factors across all 35 quartets
     (9,355 autosomal windows vs. 481 Z-chromosome chr21 windows).

Requirements:
  pip install phyde==1.0.2 physquirrel==2.0.1 biopython numpy
Usage:
  bash fetch_public_data.sh ./public_data
  python run_baseline.py --data-dir ./public_data --out-dir ./baseline_out
"""
import argparse
import csv
import math
import tempfile
from collections import Counter, defaultdict
from io import StringIO
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio import Phylo
import phyde as hd
import physquirrel as sq

TAXA7 = ["HmelRef", "Hcyd", "Htim", "Hbes", "Hnum", "Hpar", "Etal"]


def parse_fasta_bytes(p: Path) -> dict[str, bytes]:
    seqs, cur, buf = {}, None, []
    for ln in p.read_text(encoding="utf-8", errors="ignore").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf).upper().encode("ascii", errors="ignore")
            cur, buf = ln[1:].split()[0], []
        else:
            buf.append(ln)
    if cur is not None:
        seqs[cur] = "".join(buf).upper().encode("ascii", errors="ignore")
    return seqs


def load_loci(fasta_dir: Path):
    valid = np.array([ord("A"), ord("C"), ord("G"), ord("T")], dtype=np.uint8)
    auto_loci, z_loci = [], []
    for p in sorted(fasta_dir.rglob("*.fa*")):
        if p.stat().st_size == 0:
            continue
        ch = p.stem.split("_")[0]
        if ch == "chr0":
            continue
        seqs = parse_fasta_bytes(p)
        if not all(t in seqs for t in TAXA7):
            continue
        L = len(seqs[TAXA7[0]])
        if L == 0 or any(len(seqs[t]) != L for t in TAXA7):
            continue
        mat = np.vstack([np.frombuffer(seqs[t], dtype=np.uint8) for t in TAXA7])
        mask = np.isin(mat, valid).all(axis=0)
        if not mask.any():
            continue
        sub = mat[:, mask]
        if ch == "chr21":
            z_loci.append((p.stem, sub))
        elif ch.startswith("chr") and ch[3:].isdigit() and 1 <= int(ch[3:]) <= 20:
            auto_loci.append((p.stem, sub))
    return auto_loci, z_loci


def inspect_squirrel(net):
    in_deg = Counter(v for _, v in net.edges)
    retics = [n for n, d in in_deg.items() if d >= 2]
    out_map = defaultdict(list)
    for u, v in net.edges:
        out_map[u].append(v)
    hybs = []
    for r in retics:
        lvs, stack, vis = [], list(out_map[r]), set(out_map[r])
        while stack:
            u = stack.pop()
            if not out_map[u]:
                lvs.append(str(u))
            else:
                for v in out_map[u]:
                    if v not in vis:
                        vis.add(v)
                        stack.append(v)
        hybs.append("+".join(sorted(lvs)))
    return len(retics), ";".join(sorted(hybs)) if hybs else "None (tree)", net.to_string()


def run_hyde(mat: np.ndarray, outgroup: str, td: Path, tag: str):
    phy_p, map_p = td / f"{tag}.phy", td / f"{tag}.map"
    nsites = mat.shape[1]
    with open(phy_p, "w", encoding="ascii") as f:
        f.write(f"{len(TAXA7)} {nsites}\n")
        for i, t in enumerate(TAXA7):
            f.write(f"{t} {mat[i].tobytes().decode('ascii')}\n")
    with open(map_p, "w", encoding="ascii") as f:
        for t in TAXA7:
            f.write(f"{t}\t{t}\n")
    dat = hd.HydeData(str(phy_p), str(map_p), outgroup, len(TAXA7), len(TAXA7), nsites)
    ingroups = [t for t in TAXA7 if t != outgroup]
    sig = []
    for a, b, c in combinations(ingroups, 3):
        for p1, hyb, p2 in [(a, b, c), (a, c, b), (b, a, c)]:
            r = dat.test_triple(p1, hyb, p2)
            if r["Pvalue"] < 0.01 / 60 and 0.0 <= r["Gamma"] <= 1.0 and r["Zscore"] > 0:
                sig.append((p1, hyb, p2, float(r["Zscore"]), float(r["Pvalue"]), float(r["Gamma"])))
    sig.sort(key=lambda x: -x[3])
    return sig


def block_jackknife_d(loci, p1: str, p2: str, p3: str, out: str):
    i1, i2, i3, io = TAXA7.index(p1), TAXA7.index(p2), TAXA7.index(p3), TAXA7.index(out)
    abbas = np.array([int(np.sum((s[i1] == s[io]) & (s[i2] != s[io]) & (s[i3] == s[i2]))) for _, s in loci], dtype=float)
    babas = np.array([int(np.sum((s[i2] == s[io]) & (s[i1] != s[io]) & (s[i3] == s[i1]))) for _, s in loci], dtype=float)
    ta, tb = float(abbas.sum()), float(babas.sum())
    D = (ta - tb) / (ta + tb)
    loo_d = ((ta - abbas) - (tb - babas)) / np.maximum(1.0, (ta - abbas) + (tb - babas))
    se = math.sqrt(((len(loci) - 1.0) / len(loci)) * float(np.sum((loo_d - loo_d.mean()) ** 2)))
    return int(ta), int(tb), D, se, D / se


def parse_50kb_qcfs(tree_tsv: Path):
    t_idx = {t: i for i, t in enumerate(TAXA7)}
    full_mask = (1 << len(TAXA7)) - 1
    q4_list = list(combinations(TAXA7, 4))
    qcf_auto, qcf_z = defaultdict(Counter), defaultdict(Counter)
    for ln in tree_tsv.read_text(encoding="utf-8").splitlines():
        parts = ln.strip().split(None, 1)
        if len(parts) != 2:
            continue
        ch = parts[0].split("_")[0]
        is_z = ch == "chr21"
        is_auto = ch.startswith("chr") and ch[3:].isdigit() and 1 <= int(ch[3:]) <= 20
        if not (is_z or is_auto):
            continue
        tr = Phylo.read(StringIO(parts[1]), "newick")
        if not set(TAXA7).issubset({t.name for t in tr.get_terminals()}):
            continue
        splits = set()
        for cl in tr.get_nonterminals():
            m = 0
            for leaf in cl.get_terminals():
                if leaf.name in t_idx:
                    m |= 1 << t_idx[leaf.name]
            if m and m != full_mask:
                splits.add(m)
        target = qcf_z if is_z else qcf_auto
        for q in q4_list:
            ia, ib, ic, id_ = (t_idx[x] for x in q)
            qm = (1 << ia) | (1 << ib) | (1 << ic) | (1 << id_)
            pairs = [((1 << ia) | (1 << ib), (1 << ic) | (1 << id_)),
                     ((1 << ia) | (1 << ic), (1 << ib) | (1 << id_)),
                     ((1 << ia) | (1 << id_), (1 << ib) | (1 << ic))]
            for sp in splits:
                s = sp & qm
                for k, (m1, m2) in enumerate(pairs):
                    if s == m1 or s == m2:
                        target[q][k] += 1
                        break
                else:
                    continue
                break
    return q4_list, qcf_auto, qcf_z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path("./public_data"))
    ap.add_argument("--out-dir", type=Path, default=Path("./baseline_out"))
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    auto_loci, z_loci = load_loci(args.data_dir / "melpomene_fastas")
    auto_mat = np.hstack([s for _, s in auto_loci])
    z_mat = np.hstack([s for _, s in z_loci])
    print(f"Loaded {len(auto_loci)} autosomal loci ({auto_mat.shape[1]:,d} sites) and {len(z_loci)} Z-chr21 loci ({z_mat.shape[1]:,d} sites).")

    with tempfile.TemporaryDirectory() as td_str:
        sig_a = run_hyde(auto_mat, "Etal", Path(td_str), "auto")
        sig_z = run_hyde(z_mat, "Etal", Path(td_str), "zchr")
    print(f"HyDe v1.0.2 Bonferroni-sig triplets: Autosomes={len(sig_a)}/60 ({sorted({x[1] for x in sig_a})}), Z-chr21={len(sig_z)}/60 ({sorted({x[1] for x in sig_z})}).")

    subsets = [
        ("7tax_all", TAXA7),
        ("5tax_mel_cyd_bes_par_Etal", ["HmelRef", "Hcyd", "Hbes", "Hpar", "Etal"]),
        ("5tax_mel_num_bes_par_Etal", ["HmelRef", "Hnum", "Hbes", "Hpar", "Etal"]),
    ]
    for lbl, mat, stride in [("Auto_stride50", auto_mat, 50), ("Auto_stride10", auto_mat, 10), ("Auto_full_10M", auto_mat, 1), ("Z_chr21", z_mat, 1)]:
        d = {t: mat[i, ::stride].tobytes().decode("ascii") for i, t in enumerate(TAXA7)}
        for sid, st in subsets:
            net = sq.squirrel(sq.delta_heuristic_from_msa(sq.MSA({t: d[t] for t in st})), outgroup="Etal")
            nr, hyb, _ = inspect_squirrel(net)
            print(f"  Squirrel [{lbl:13s} | {sid:25s}] retic={nr} hybrid={hyb}")

    for p1, p2, p3 in [("HmelRef", "Hnum", "Hpar"), ("HmelRef", "Hcyd", "Hpar"), ("Hbes", "Hnum", "Hpar")]:
        _, _, da, _, za = block_jackknife_d(auto_loci, p1, p2, p3, "Etal")
        _, _, dz, _, zz = block_jackknife_d(z_loci, p1, p2, p3, "Etal")
        print(f"  ABBA-BABA ({p1},{p2},{p3}; Etal): Auto D={da:+.4f} (Z={za:+.2f}) | Z-chr D={dz:+.4f} (Z={zz:+.2f})")

    q4, qa, qz = parse_50kb_qcfs(args.data_dir / "melpomeneClade.50KBSliding.allTrees.nwk.tsv")
    flips = [q for q in q4 if max(range(3), key=lambda k: qa[q][k]) != max(range(3), key=lambda k: qz[q][k])]
    print(f"50 kb gene-tree quartets: {len(flips)}/{len(q4)} majority-topology flips Auto vs Z-chr21; containing Hpar: {sum('Hpar' in q for q in flips)}/{len(flips)}.")


if __name__ == "__main__":
    main()
