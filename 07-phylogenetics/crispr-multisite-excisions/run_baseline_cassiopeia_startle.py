#!/usr/bin/env python3
"""Reproduce the KP-Tracer multisite Cas9 excision baseline audit (Cassiopeia 2.1.0 & Startle 1.0).

Downloads Yang et al. (Cell, 2022) KP-Tracer allele table directly from Zenodo record 5847462
(verifying exact SHA-256 checksum; raw upstream archives are never mirrored in this repository),
extracts the 10 high-excision lung adenocarcinoma tumors (2,978 cells; 1,297 unique barcode
profiles), and compares each solver on:
  1. Flattened 3C-column character matrices (standard KP-Tracer / Cassiopeia / Startle encoding,
     where a physical 2-site or 3-site spanning deletion is copied across 2-3 adjacent columns)
  2. Single-event excision-collapsed matrices (the exact same cells and physical edits, retaining
     each spanning deletion once at its anchor slot and masking duplicate adjacent copies as `-1`).

Requirements:
  - Python 3.9+, pandas, cassiopeia-lineage==2.1.0 (for Cassiopeia runs)
  - Optional: compiled Startle 1.0 binary (`--startle-bin /path/to/startle`)
  - Optional: `--allele-table /path/to/KPTracer.alleleTable.FINAL.txt` to skip downloading.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ZENODO_TAR_URL = "https://zenodo.org/records/5847462/files/KPTracer-Data.tar.gz?download=1"
ARCHIVE_SHA256 = "cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97"
ALLELE_TABLE_SHA256 = "45c1f3601bc17516f395eddea734f79879236ab33f75b2e1b4e3352799b7401b"

FOCAL_TUMORS = [
    "3505_Lkb1_T3",
    "3703_NT_T2",
    "3457_Apc_T2",
    "3458_Apc_T1",
    "3510_Apc_T2",
    "3703_NT_T1",
    "3432_NT_T2",
    "3520_NT_T1",
    "3454_Lkb1_T3",
    "3505_Lkb1_T2",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_allele_table(cache_dir: Path, provided: Path | None) -> Path:
    if provided is not None:
        digest = sha256_file(provided)
        if digest != ALLELE_TABLE_SHA256:
            raise ValueError(f"SHA-256 mismatch on {provided}: got {digest}, expected {ALLELE_TABLE_SHA256}")
        return provided

    target = cache_dir / "KPTracer.alleleTable.FINAL.txt"
    if target.exists():
        if sha256_file(target) == ALLELE_TABLE_SHA256:
            return target
        target.unlink()

    cache_dir.mkdir(parents=True, exist_ok=True)
    tar_path = cache_dir / "KPTracer-Data.tar.gz"
    print(f"Downloading Zenodo 5847462 archive to {tar_path} ...")
    urllib.request.urlretrieve(ZENODO_TAR_URL, tar_path)
    with tarfile.open(tar_path, "r:gz") as tf:
        for member in tf.getmembers():
            if member.name.endswith("KPTracer.alleleTable.FINAL.txt"):
                with tf.extractfile(member) as src, open(target, "wb") as dst:
                    dst.write(src.read())
                break
    digest = sha256_file(target)
    if digest != ALLELE_TABLE_SHA256:
        raise ValueError(f"SHA-256 mismatch after extract: got {digest}, expected {ALLELE_TABLE_SHA256}")
    return target


def is_unedited_or_missing(tok: str) -> bool:
    t = tok.strip()
    return (not t) or t in ("NONE", "NA", "NC", "nan", "-") or ("[None]" in t)


def classify_cassette(r1: str, r2: str, r3: str) -> str:
    m1, m2, m3 = is_unedited_or_missing(r1), is_unedited_or_missing(r2), is_unedited_or_missing(r3)
    if m1 and m2 and m3:
        return "unedited_or_missing"
    if (not m1) and r1 == r2 and r2 == r3:
        return "excision_r1_r2_r3"
    if (not m1) and r1 == r2:
        return "excision_r1_r2"
    if (not m2) and r2 == r3:
        return "excision_r2_r3"
    return "independent_site_indels"


def parse_clades(nwk: str, expected_leaves: set[str]) -> set[frozenset[str]]:
    s = nwk.strip().rstrip(";").strip()
    children: dict[int, list[int]] = defaultdict(list)
    names: dict[int, str] = {}
    ctr = [0]

    def parse(pos: int) -> tuple[int, int]:
        nid = ctr[0]
        ctr[0] += 1
        if s[pos] == "(":
            pos += 1
            while True:
                cid, pos = parse(pos)
                children[nid].append(cid)
                if pos < len(s) and s[pos] == ",":
                    pos += 1
                elif pos < len(s) and s[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(s) and s[pos] not in ",()":
            pos += 1
        tok = s[start:pos].split(":")[0].strip().strip("'\"")
        if tok and not children[nid]:
            names[nid] = tok
        return nid, pos

    root, _ = parse(0)
    desc: dict[int, frozenset[str]] = {}

    def dfs(u: int) -> frozenset[str]:
        if not children[u]:
            desc[u] = frozenset([names[u]])
        else:
            acc: set[str] = set()
            for c in children[u]:
                acc.update(dfs(c))
            desc[u] = frozenset(acc)
        return desc[u]

    all_leaves = dfs(root)
    assert all_leaves == expected_leaves
    n = len(all_leaves)
    return {d for d in desc.values() if 2 <= len(d) < n}


def build_tumor_matrices(allele_table: Path, max_cassettes: int = 24) -> tuple[dict, dict]:
    """Compute atlas-wide excision census across all 133 tumors and build flattened vs.
    single-event excision-collapsed matrices for the 10 focal tumors."""
    atlas = Counter()
    by_tumor: dict[str, dict[str, dict[str, tuple[str, str, str]]]] = {t: defaultdict(dict) for t in FOCAL_TUMORS}
    cas_cov: dict[str, Counter] = {t: Counter() for t in FOCAL_TUMORS}

    with open(allele_table, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            r1 = "NA" if row["r1"].strip() in ("NONE", "NC", "nan", "") else row["r1"].strip()
            r2 = "NA" if row["r2"].strip() in ("NONE", "NC", "nan", "") else row["r2"].strip()
            r3 = "NA" if row["r3"].strip() in ("NONE", "NC", "nan", "") else row["r3"].strip()
            kind = classify_cassette(r1, r2, r3)
            atlas["total_rows"] += 1
            atlas[kind] += 1
            t = row["Tumor"]
            if t in by_tumor:
                by_tumor[t][row["cellBC"]][row["intBC"]] = (r1, r2, r3)
                cas_cov[t][row["intBC"]] += 1

    prepared = {}
    for t in FOCAL_TUMORS:
        cassettes = [ib for ib, _ in cas_cov[t].most_common(max_cassettes)]
        cassettes.sort()
        cells = sorted(by_tumor[t].keys())
        # Deduplicate identical raw cassette profiles (standard Cassiopeia/Startle preprocessing)
        seen_profiles = {}
        leaf_ids = []
        for cid in cells:
            prof = tuple(by_tumor[t][cid].get(ib, ("NA", "NA", "NA")) for ib in cassettes)
            if prof not in seen_profiles:
                seen_profiles[prof] = cid
                leaf_ids.append(cid)

        cols = [f"{ib}_r{s+1}" for ib in cassettes for s in range(3)]
        token_maps = [{} for _ in cols]
        next_ids = [1 for _ in cols]
        flat_mat = []
        coll_mat = []
        dup_removed = 0
        edited_rows = 0
        exc_rows = 0

        for cid in cells:
            for ib in cassettes:
                if ib in by_tumor[t][cid]:
                    k = classify_cassette(*by_tumor[t][cid][ib])
                    if k != "unedited_or_missing":
                        edited_rows += 1
                        if k.startswith("excision_"):
                            exc_rows += 1

        for cid in leaf_ids:
            f_row = []
            c_row = []
            for ci, ib in enumerate(cassettes):
                r1, r2, r3 = by_tumor[t][cid].get(ib, ("NA", "NA", "NA"))
                kind = classify_cassette(r1, r2, r3)
                vals = []
                for s, tok in enumerate((r1, r2, r3)):
                    j = ci * 3 + s
                    if tok == "NA":
                        vals.append(-1)
                    elif "[None]" in tok:
                        vals.append(0)
                    else:
                        if tok not in token_maps[j]:
                            token_maps[j][tok] = next_ids[j]
                            next_ids[j] += 1
                        vals.append(token_maps[j][tok])
                f_row.extend(vals)
                c_vals = list(vals)
                if kind == "excision_r1_r2_r3":
                    c_vals[1] = -1
                    c_vals[2] = -1
                    dup_removed += 2
                elif kind == "excision_r1_r2":
                    c_vals[1] = -1
                    dup_removed += 1
                elif kind == "excision_r2_r3":
                    c_vals[2] = -1
                    dup_removed += 1
                c_row.extend(c_vals)
            flat_mat.append(f_row)
            coll_mat.append(c_row)

        prepared[t] = {
            "n_cells": len(cells),
            "n_uniq": len(leaf_ids),
            "cassettes": cassettes,
            "cols": cols,
            "leaf_ids": leaf_ids,
            "flat_matrix": flat_mat,
            "collapsed_matrix": coll_mat,
            "dup_entries_removed": dup_removed,
            "edited_rows": edited_rows,
            "excision_rows": exc_rows,
            "excision_pct": round(100.0 * exc_rows / max(1, edited_rows), 1),
        }
    return dict(atlas), prepared


def run_startle_large(
    startle_bin: str, leaves: list[str], cols: list[str], matrix: list[list[int]],
    seed_nwk: str, td: Path, tag: str, seed: int = 42, iterations: int = 200,
) -> str:
    keep = [j for j in range(len(cols)) if any(row[j] > 0 for row in matrix)]
    cols_k = [cols[j] for j in keep]
    mat_k = [[row[j] for j in keep] for row in matrix]
    csv_p = td / f"{tag}_mat.csv"
    pri_p = td / f"{tag}_pri.csv"
    seed_p = td / f"{tag}_seed.nwk"
    with open(csv_p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([""] + cols_k)
        for leaf, row in zip(leaves, mat_k):
            w.writerow([leaf] + row)
    with open(pri_p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["character", "state", "probability"])
        for j, col in enumerate(cols_k):
            sts = sorted({row[j] for row in mat_k if row[j] > 0})
            for st in sts:
                w.writerow([col, st, f"{1.0 / max(1, len(sts)):.6f}"])
    seed_p.write_text(seed_nwk, encoding="utf-8")
    out_pref = td / f"{tag}_st"
    cmd = [
        startle_bin, "large", str(csv_p), str(pri_p), str(seed_p),
        "--output", str(out_pref), "--unweighted", "--iterations", str(iterations),
        "--random-seed", str(seed), "--threads", "4",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return Path(f"{out_pref}_tree.newick").read_text(encoding="utf-8").strip()


def main() -> int:
    ap = argparse.ArgumentParser(description="Reproduce KP-Tracer multisite excision baseline comparison.")
    ap.add_argument("--allele-table", type=Path, default=None, help="Path to local KPTracer.alleleTable.FINAL.txt")
    ap.add_argument("--cache-dir", type=Path, default=Path(".cache_zenodo_5847462"))
    ap.add_argument("--startle-bin", type=str, default=None, help="Optional path to compiled Startle 1.0 binary")
    ap.add_argument("--out-json", type=Path, default=None, help="Optional path to write summary JSON")
    args = ap.parse_args()

    allele_path = ensure_allele_table(args.cache_dir, args.allele_table)
    atlas, prepared = build_tumor_matrices(allele_path)
    edited = atlas["total_rows"] - atlas["unedited_or_missing"]
    exc = atlas["excision_r1_r2"] + atlas["excision_r2_r3"] + atlas["excision_r1_r2_r3"]
    print(f"Atlas census (133 tumors): {atlas['total_rows']:,} rows ({edited:,} edited), "
          f"{exc:,} spanning excisions ({100.0 * exc / edited:.1f}%: "
          f"{atlas['excision_r1_r2']:,} r1-r2, {atlas['excision_r2_r3']:,} r2-r3, {atlas['excision_r1_r2_r3']:,} r1-r2-r3)")

    try:
        import pandas as pd
        import cassiopeia as cas
    except ImportError:
        print("Install `pandas` and `cassiopeia-lineage==2.1.0` to run tree baselines.", file=sys.stderr)
        return 1

    summary = {}
    with tempfile.TemporaryDirectory() as td_str:
        td = Path(td_str)
        for t in FOCAL_TUMORS:
            info = prepared[t]
            leaves, cols = info["leaf_ids"], info["cols"]
            lset = set(leaves)
            df_f = pd.DataFrame(info["flat_matrix"], index=leaves, columns=cols)
            df_c = pd.DataFrame(info["collapsed_matrix"], index=leaves, columns=cols)

            t_vg_f = cas.data.CassiopeiaTree(character_matrix=df_f.copy(), missing_state_indicator=-1)
            cas.solver.VanillaGreedySolver().solve(t_vg_f)
            t_vg_c = cas.data.CassiopeiaTree(character_matrix=df_c.copy(), missing_state_indicator=-1)
            cas.solver.VanillaGreedySolver().solve(t_vg_c)
            t_mc_f = cas.data.CassiopeiaTree(character_matrix=df_f.copy(), missing_state_indicator=-1)
            cas.solver.MaxCutGreedySolver().solve(t_mc_f)
            t_mc_c = cas.data.CassiopeiaTree(character_matrix=df_c.copy(), missing_state_indicator=-1)
            cas.solver.MaxCutGreedySolver().solve(t_mc_c)

            cl_vg_f = parse_clades(t_vg_f.get_newick(), lset)
            cl_vg_c = parse_clades(t_vg_c.get_newick(), lset)
            cl_mc_f = parse_clades(t_mc_f.get_newick(), lset)
            cl_mc_c = parse_clades(t_mc_c.get_newick(), lset)

            row_out = {
                "n_cells": info["n_cells"],
                "n_uniq": info["n_uniq"],
                "n_cassettes": len(info["cassettes"]),
                "excision_pct": info["excision_pct"],
                "dup_entries_removed": info["dup_entries_removed"],
                "cass_vg_flat": len(cl_vg_f),
                "cass_vg_flipped": len(cl_vg_f - cl_vg_c),
                "cass_mc_flat": len(cl_mc_f),
                "cass_mc_flipped": len(cl_mc_f - cl_mc_c),
            }

            if args.startle_bin:
                t_nj_f = cas.data.CassiopeiaTree(character_matrix=df_f.copy(), missing_state_indicator=-1)
                cas.solver.NeighborJoiningSolver(add_root=True).solve(t_nj_f)
                t_nj_c = cas.data.CassiopeiaTree(character_matrix=df_c.copy(), missing_state_indicator=-1)
                cas.solver.NeighborJoiningSolver(add_root=True).solve(t_nj_c)
                st_f = run_startle_large(args.startle_bin, leaves, cols, info["flat_matrix"], t_nj_f.get_newick(), td, f"{t}_f")
                st_c = run_startle_large(args.startle_bin, leaves, cols, info["collapsed_matrix"], t_nj_c.get_newick(), td, f"{t}_c")
                st_cs = run_startle_large(args.startle_bin, leaves, cols, info["collapsed_matrix"], t_nj_f.get_newick(), td, f"{t}_cs")
                cl_st_f = parse_clades(st_f, lset)
                cl_st_c = parse_clades(st_c, lset)
                cl_st_cs = parse_clades(st_cs, lset)
                cons_f = cl_vg_f & cl_st_f
                cons_c = cl_vg_c & cl_st_c
                row_out.update({
                    "startle_flat": len(cl_st_f),
                    "startle_flipped": len(cl_st_f - cl_st_c),
                    "startle_sameseed_flipped": len(cl_st_f - cl_st_cs),
                    "flat_consensus": len(cons_f),
                    "flat_consensus_lost": len(cons_f - cons_c),
                })

            summary[t] = row_out
            print(f"{t:14s} | N={info['n_uniq']:3d} Cas={len(info['cassettes']):2d} Exc={info['excision_pct']:4.1f}% | "
                  f"CassVG flipped={row_out['cass_vg_flipped']:3d}/{row_out['cass_vg_flat']:3d} "
                  f"({100.0 * row_out['cass_vg_flipped'] / max(1, row_out['cass_vg_flat']):4.1f}%)")

    if args.out_json:
        args.out_json.write_text(json.dumps({"atlas": atlas, "tumors": summary}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
