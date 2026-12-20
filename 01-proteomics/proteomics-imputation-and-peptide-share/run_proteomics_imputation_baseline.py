#!/usr/bin/env python3
"""
Reproducible 100-seed label-free proteomics imputation and Reactome Release 99
pathway benchmark.

Reproduces the imputation stability audit on two open, un-imputed MaxQuant tables:
  1. HYE124 triple-proteome spike-in benchmark (Navarro et al., Nature Biotechnology
     2016; Van Puyvelde et al., Scientific Data 2022; PRIDE PXD028735 / Zenodo
     24418695): 3 vs. 3 Q-Exactive DDA runs with known ratios Human 1:1
     (log2FC = 0.0), Yeast 2:1 (log2FC = -1.0), and E. coli 1:4 (log2FC = +2.0).
  2. Foll et al. (2018) human cutaneous squamous cell carcinoma (cSCC) cohort
     (Zenodo 17177151): 13 metast_cSCC vs. 6 RDEB_cSCC independent biological donors,
     with downstream Reactome Release 99 over-representation analysis (BH <= 0.05)
     across 100 Perseus random seeds.

Compares:
  - Complete-case analysis (na.omit; zero imputation)
  - Native NA-tolerant limma (no imputation, va >= 1 & vb >= 1 & df >= 1)
  - Deterministic MinDet (1st percentile per column)
  - Perseus normal imputation (width = 0.3, downshift = 1.8) across 100 seeds
under exact Smyth (2004) empirical Bayes moderated t-tests (limma 4.0.1 closed form)
and unmoderated two-sample Welch t-tests (BH <= 0.05).

Dependencies: numpy, scipy (standard scientific Python stack; no R installation required).
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np
from scipy import optimize, special, stats

GN_RE = re.compile(r"\bGN=([A-Za-z0-9_.-]+)")


def smyth_eb_moderated_t(Xa: np.ndarray, Xb: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact Smyth (2004) empirical Bayes moderated two-sample t-test (limma), supporting per-row NAs."""
    na = np.sum(~np.isnan(Xa), axis=1).astype(float)
    nb = np.sum(~np.isnan(Xb), axis=1).astype(float)
    df = na + nb - 2.0
    ma = np.nanmean(Xa, axis=1)
    mb = np.nanmean(Xb, axis=1)
    ss_a = np.nansum((Xa - ma[:, None]) ** 2, axis=1)
    ss_b = np.nansum((Xb - mb[:, None]) ** 2, axis=1)
    s2 = np.maximum((ss_a + ss_b) / np.maximum(df, 1.0), 1e-12)
    z = np.log(s2)
    e = z - special.digamma(0.5 * df) + np.log(0.5 * df)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1) - np.mean(special.polygamma(1, 0.5 * df)))
    if evar <= 1e-8:
        d0 = 1e6
        s02 = float(math.exp(emean))
    else:
        def f(x: float) -> float:
            return float(special.polygamma(1, 0.5 * x) - evar)
        lo, hi = 1e-4, 1e4
        while f(lo) < 0:
            lo *= 0.1
        while f(hi) > 0:
            hi *= 10.0
        d0 = float(optimize.brentq(f, lo, hi, xtol=1e-11))
        s02 = float(math.exp(emean + float(special.digamma(0.5 * d0)) - math.log(0.5 * d0)))
    s2_post = (d0 * s02 + df * s2) / (d0 + df)
    se = np.sqrt(s2_post * (1.0 / na + 1.0 / nb))
    tstat = (mb - ma) / se
    pvals = 2.0 * stats.t.sf(np.abs(tstat), df=df + d0)
    return mb - ma, pvals, d0


def welch_t(Xa: np.ndarray, Xb: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two-sample Welch t-test with safe zero-variance handling."""
    na, nb = Xa.shape[1], Xb.shape[1]
    ma, mb = Xa.mean(axis=1), Xb.mean(axis=1)
    va = Xa.var(axis=1, ddof=1)
    vb = Xb.var(axis=1, ddof=1)
    v_sum = va / na + vb / nb
    se = np.sqrt(np.maximum(v_sum, 1e-24))
    tstat = (mb - ma) / se
    num = np.maximum(v_sum, 1e-24) ** 2
    den = (va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1)
    df = np.where(den > 0, num / np.maximum(den, 1e-30), na + nb - 2)
    pvals = np.where(
        v_sum > 1e-20,
        2.0 * stats.t.sf(np.abs(tstat), df=df),
        np.where(np.abs(mb - ma) > 1e-12, 0.0, 1.0),
    )
    return mb - ma, pvals


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg FDR adjustment."""
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(pvals, kind="mergesort")
    ranked = pvals[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adj
    return out


def load_fasta_gene_map(fasta_path: Path) -> dict[str, str]:
    """Map UniProt accessions (and full sp|...|... IDs) to gene symbols from FASTA headers."""
    gmap: dict[str, str] = {}
    if not fasta_path.exists():
        return gmap
    with fasta_path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            m = GN_RE.search(line)
            if not m:
                continue
            gene = m.group(1).upper()
            tok = line[1:].split()[0]
            gmap[tok] = gene
            parts = tok.split("|")
            if len(parts) >= 2:
                gmap[parts[1]] = gene
    return gmap


def run_hye124(data_dir: Path, out_dir: Path, n_seeds: int = 100) -> list[dict]:
    pg = data_dir / "maxquant_dda_qexactive" / "maxquant_dda_qexactive" / "proteinGroups.txt"
    fasta = data_dir / "maxquant_dda_qexactive" / "maxquant_dda_qexactive" / "p34486_Proteobench_TripleProteome_20240614.fasta"
    gmap = load_fasta_gene_map(fasta)
    a_cols = [f"LFQ intensity LFQ_Orbitrap_DDA_Condition_A_Sample_Alpha_0{i}" for i in (1, 2, 3)]
    b_cols = [f"LFQ intensity LFQ_Orbitrap_DDA_Condition_B_Sample_Alpha_0{i}" for i in (1, 2, 3)]

    total_rows, excluded_rows = 0, 0
    retained_species = {"HUMAN": 0, "YEAST": 0, "ECOLI": 0, "CHIMERA": 0, "OTHER": 0}
    total_cells, missing_cells = 0, 0
    kept = []

    with pg.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            total_rows += 1
            if r.get("Reverse") == "+" or r.get("Potential contaminant") == "+" or r.get("Only identified by site") == "+":
                excluded_rows += 1
                continue
            xa = [float(r[c]) if r[c] else 0.0 for c in a_cols]
            xb = [float(r[c]) if r[c] else 0.0 for c in b_cols]
            total_cells += 6
            missing_cells += sum(v == 0.0 for v in xa + xb)
            pids = r["Protein IDs"]
            has_h, has_y, has_e = "_HUMAN" in pids, "_YEAST" in pids, "_ECOLI" in pids
            n_sp = int(has_h) + int(has_y) + int(has_e)
            if n_sp > 1:
                sp = "CHIMERA"
            elif has_h:
                sp = "HUMAN"
            elif has_y:
                sp = "YEAST"
            elif has_e:
                sp = "ECOLI"
            else:
                sp = "OTHER"
            retained_species[sp] += 1

            va, vb = sum(v > 0 for v in xa), sum(v > 0 for v in xb)
            if va < 2 and vb < 2:
                continue
            pid0 = pids.split(";")[0]
            entry = pid0.split("|")[2] if pid0.count("|") >= 2 else pid0
            gene = gmap.get(pid0, entry)
            kept.append({
                "pid0": pid0,
                "gene": gene,
                "species": sp,
                "va": va,
                "vb": vb,
                "la": [math.log2(v) if v > 0 else np.nan for v in xa],
                "lb": [math.log2(v) if v > 0 else np.nan for v in xb],
            })

    X = np.array([row["la"] + row["lb"] for row in kept], dtype=float)
    sp_arr = np.array([row["species"] for row in kept])
    va_arr = np.array([row["va"] for row in kept])
    vb_arr = np.array([row["vb"] for row in kept])
    miss_mask = np.isnan(X)
    col_means = np.nanmean(X, axis=0)
    col_sds = np.nanstd(X, axis=0, ddof=1)
    col_q01 = np.nanpercentile(X, 1.0, axis=0)

    n_filt = len(kept)
    n_h = int((sp_arr == "HUMAN").sum())
    n_y = int((sp_arr == "YEAST").sum())
    n_e = int((sp_arr == "ECOLI").sum())
    print(f"HYE124: total={total_rows}, excluded={excluded_rows}, retained={total_rows - excluded_rows}, "
          f"missing={missing_cells}/{total_cells} ({100*missing_cells/total_cells:.1f}%)")
    print(f"  filtered (>=2 valid in >=1 group): {n_filt} (HUMAN={n_h}, YEAST={n_y}, ECOLI={n_e}, imputed_cells={int(miss_mask.sum())})")

    summary_rows = []

    # 1. Complete-case (na.omit)
    cc_mask = ~miss_mask.any(axis=1)
    imp_row_mask = miss_mask.any(axis=1)
    X_cc = X[cc_mask]
    sp_cc = sp_arr[cc_mask]
    _, p_cc_limma, _ = smyth_eb_moderated_t(X_cc[:, :3], X_cc[:, 3:])
    sig_cc_limma = bh_adjust(p_cc_limma) <= 0.05
    _, p_cc_welch = welch_t(X_cc[:, :3], X_cc[:, 3:])
    sig_cc_welch = bh_adjust(p_cc_welch) <= 0.05
    e_lost_filt = n_e - int((sp_cc == "ECOLI").sum())
    for tname, sig_vec in [("limma (Smyth eBayes)", sig_cc_limma), ("Welch t-test", sig_cc_welch)]:
        fp_h = int((sig_vec & (sp_cc == "HUMAN")).sum())
        tp_y = int((sig_vec & (sp_cc == "YEAST")).sum())
        tp_e = int((sig_vec & (sp_cc == "ECOLI")).sum())
        tot_s = int(sig_vec.sum())
        fdp = 100.0 * fp_h / max(1, tot_s)
        summary_rows.append({
            "cohort": "HYE124 (PXD028735, 3 vs 3)",
            "method": "Complete-case (na.omit)",
            "test": tname,
            "tested_proteins": int(cc_mask.sum()),
            "imputed_cells": 0,
            "mean_sig_proteins": tot_s,
            "min_sig_proteins": tot_s,
            "max_sig_proteins": tot_s,
            "always_pass_100": tot_s,
            "seed_unstable_proteins": 0,
            "mean_human_1to1_fp": fp_h,
            "min_human_1to1_fp": fp_h,
            "max_human_1to1_fp": fp_h,
            "mean_fdp_pct": round(fdp, 2),
            "imputed_row_fdp_pct": "",
            "mean_yeast_tp": tp_y,
            "mean_ecoli_tp": tp_e,
            "ecoli_discarded_pct_filtered": round(100.0 * e_lost_filt / n_e, 1),
            "proteins_discarded_pct_filtered": round(100.0 * (n_filt - int(cc_mask.sum())) / n_filt, 1),
        })

    # 2. Native NA-tolerant limma (no imputation, va>=1 & vb>=1 & df>=1)
    nat_mask = (va_arr >= 1) & (vb_arr >= 1) & ((va_arr + vb_arr) >= 3)
    nat_partial = nat_mask & ((va_arr < 3) | (vb_arr < 3))
    _, p_nat, _ = smyth_eb_moderated_t(X[nat_mask, :3], X[nat_mask, 3:])
    sig_nat = bh_adjust(p_nat) <= 0.05
    sp_nat = sp_arr[nat_mask]
    part_in_nat = nat_partial[nat_mask]
    fp_nat = int((sig_nat & (sp_nat == "HUMAN")).sum())
    tot_nat = int(sig_nat.sum())
    part_sig = int((sig_nat & part_in_nat).sum())
    part_fp = int((sig_nat & part_in_nat & (sp_nat == "HUMAN")).sum())
    e_lost_nat = n_e - int((sp_nat == "ECOLI").sum())
    summary_rows.append({
        "cohort": "HYE124 (PXD028735, 3 vs 3)",
        "method": "Native NA-tolerant (no imputation, va>=1 & vb>=1)",
        "test": "limma (Smyth eBayes)",
        "tested_proteins": int(nat_mask.sum()),
        "imputed_cells": 0,
        "mean_sig_proteins": tot_nat,
        "min_sig_proteins": tot_nat,
        "max_sig_proteins": tot_nat,
        "always_pass_100": tot_nat,
        "seed_unstable_proteins": 0,
        "mean_human_1to1_fp": fp_nat,
        "min_human_1to1_fp": fp_nat,
        "max_human_1to1_fp": fp_nat,
        "mean_fdp_pct": round(100.0 * fp_nat / max(1, tot_nat), 2),
        "imputed_row_fdp_pct": round(100.0 * part_fp / max(1, part_sig), 2) if part_sig else "",
        "mean_yeast_tp": int((sig_nat & (sp_nat == "YEAST")).sum()),
        "mean_ecoli_tp": int((sig_nat & (sp_nat == "ECOLI")).sum()),
        "ecoli_discarded_pct_filtered": round(100.0 * e_lost_nat / n_e, 1),
        "proteins_discarded_pct_filtered": round(100.0 * (n_filt - int(nat_mask.sum())) / n_filt, 1),
    })

    # 3. Deterministic MinDet (1st percentile per column)
    X_md = X.copy()
    for j in range(6):
        X_md[miss_mask[:, j], j] = col_q01[j]
    _, p_md_l, _ = smyth_eb_moderated_t(X_md[:, :3], X_md[:, 3:])
    sig_md_l = bh_adjust(p_md_l) <= 0.05
    _, p_md_w = welch_t(X_md[:, :3], X_md[:, 3:])
    sig_md_w = bh_adjust(p_md_w) <= 0.05
    n_imp_hye = int(miss_mask.sum())
    for tname, sig_vec in [("limma (Smyth eBayes)", sig_md_l), ("Welch t-test", sig_md_w)]:
        fp_h = int((sig_vec & (sp_arr == "HUMAN")).sum())
        tp_y = int((sig_vec & (sp_arr == "YEAST")).sum())
        tp_e = int((sig_vec & (sp_arr == "ECOLI")).sum())
        tot_s = int(sig_vec.sum())
        fdp = 100.0 * fp_h / max(1, tot_s)
        imp_s = int((sig_vec & imp_row_mask).sum())
        imp_fp = int((sig_vec & imp_row_mask & (sp_arr == "HUMAN")).sum())
        imp_fdp = 100.0 * imp_fp / max(1, imp_s) if imp_s > 0 else 0.0
        summary_rows.append({
            "cohort": "HYE124 (PXD028735, 3 vs 3)",
            "method": "MinDet (1st percentile)",
            "test": tname,
            "tested_proteins": n_filt,
            "imputed_cells": n_imp_hye,
            "mean_sig_proteins": tot_s,
            "min_sig_proteins": tot_s,
            "max_sig_proteins": tot_s,
            "always_pass_100": tot_s,
            "seed_unstable_proteins": 0,
            "mean_human_1to1_fp": fp_h,
            "min_human_1to1_fp": fp_h,
            "max_human_1to1_fp": fp_h,
            "mean_fdp_pct": round(fdp, 2),
            "imputed_row_fdp_pct": round(imp_fdp, 2) if imp_s > 0 else "",
            "mean_yeast_tp": tp_y,
            "mean_ecoli_tp": tp_e,
            "ecoli_discarded_pct_filtered": 0.0,
            "proteins_discarded_pct_filtered": 0.0,
        })

    # 4. Perseus (width=0.3, downshift=1.8) across 100 random seeds
    for tname, use_welch in [("limma (Smyth eBayes)", False), ("Welch t-test", True)]:
        pass_cnt = np.zeros(n_filt, dtype=int)
        fc_accum = np.zeros(n_filt, dtype=float)
        tot_list, fp_list, y_list, e_list, fdp_list, imp_fdp_list = [], [], [], [], [], []
        for s in range(n_seeds):
            rng = np.random.default_rng(100000 + s)
            Xi = X.copy()
            for j in range(6):
                mj = miss_mask[:, j]
                if mj.any():
                    Xi[mj, j] = rng.normal(col_means[j] - 1.8 * col_sds[j], 0.3 * col_sds[j], size=int(mj.sum()))
            if use_welch:
                fc, pv = welch_t(Xi[:, :3], Xi[:, 3:])
            else:
                fc, pv, _ = smyth_eb_moderated_t(Xi[:, :3], Xi[:, 3:])
            sig = bh_adjust(pv) <= 0.05
            pass_cnt += sig.astype(int)
            fc_accum += fc
            fp_h = int((sig & (sp_arr == "HUMAN")).sum())
            tp_y = int((sig & (sp_arr == "YEAST")).sum())
            tp_e = int((sig & (sp_arr == "ECOLI")).sum())
            tot_s = int(sig.sum())
            tot_list.append(tot_s)
            fp_list.append(fp_h)
            y_list.append(tp_y)
            e_list.append(tp_e)
            fdp_list.append(100.0 * fp_h / max(1, tot_s))
            imp_s = int((sig & imp_row_mask).sum())
            if imp_s > 0:
                imp_fp = int((sig & imp_row_mask & (sp_arr == "HUMAN")).sum())
                imp_fdp_list.append(100.0 * imp_fp / imp_s)
        always = int((pass_cnt == n_seeds).sum())
        unstable = int(((pass_cnt > 0) & (pass_cnt < n_seeds)).sum())
        mean_imp_fdp = round(float(np.mean(imp_fdp_list)), 2) if imp_fdp_list else ""
        summary_rows.append({
            "cohort": "HYE124 (PXD028735, 3 vs 3)",
            "method": "Perseus (100 seeds, w=0.3, d=1.8)",
            "test": tname,
            "tested_proteins": n_filt,
            "imputed_cells": n_imp_hye,
            "mean_sig_proteins": round(float(np.mean(tot_list)), 1),
            "min_sig_proteins": int(min(tot_list)),
            "max_sig_proteins": int(max(tot_list)),
            "always_pass_100": always,
            "seed_unstable_proteins": unstable,
            "mean_human_1to1_fp": round(float(np.mean(fp_list)), 1),
            "min_human_1to1_fp": int(min(fp_list)),
            "max_human_1to1_fp": int(max(fp_list)),
            "mean_fdp_pct": round(float(np.mean(fdp_list)), 2),
            "imputed_row_fdp_pct": mean_imp_fdp,
            "mean_yeast_tp": round(float(np.mean(y_list)), 1),
            "mean_ecoli_tp": round(float(np.mean(e_list)), 1),
            "ecoli_discarded_pct_filtered": 0.0,
            "proteins_discarded_pct_filtered": 0.0,
        })
        if not use_welch:
            fp_rows = []
            for i in range(n_filt):
                if sp_arr[i] == "HUMAN" and (pass_cnt[i] > 0 or sig_md_l[i]):
                    fp_rows.append({
                        "protein_id": kept[i]["pid0"],
                        "uniprot_entry": kept[i]["gene"],
                        "true_ratio": "1:1 (log2FC = 0.0)",
                        "valid_cond_a": kept[i]["va"],
                        "valid_cond_b": kept[i]["vb"],
                        "mean_imputed_log2fc_perseus": round(float(fc_accum[i] / n_seeds), 2),
                        "perseus_limma_pass_seeds_of_100": int(pass_cnt[i]),
                        "mindet_limma_significant": "Yes" if sig_md_l[i] else "No",
                        "mindet_welch_significant": "Yes" if sig_md_w[i] else "No",
                    })
            fp_rows.sort(key=lambda r: (-r["perseus_limma_pass_seeds_of_100"], -abs(r["mean_imputed_log2fc_perseus"])))
            fp_csv = out_dir / "hye124_false_positive_humans.csv"
            with fp_csv.open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(fp_rows[0].keys()))
                w.writeheader()
                w.writerows(fp_rows)

    return summary_rows


def run_foll(data_dir: Path, out_dir: Path, n_seeds: int = 100) -> list[dict]:
    pg = data_dir / "foll_MaxQuant_Protein_Groups.tabular"
    gmt = data_dir / "ReactomePathways.gmt"

    with pg.open(encoding="utf-8") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        a_cols = [c for c in rdr.fieldnames if c.startswith("Intensity ") and "metast_cSCC" in c]
        b_cols = [c for c in rdr.fieldnames if c.startswith("Intensity ") and "RDEB_cSCC" in c]
        na, nb = len(a_cols), len(b_cols)
        kept = []
        for r in rdr:
            if r.get("Reverse") == "+" or r.get("Potential contaminant") == "+" or r.get("Only identified by site") == "+":
                continue
            xa = [float(r[c]) if r[c] else 0.0 for c in a_cols]
            xb = [float(r[c]) if r[c] else 0.0 for c in b_cols]
            va, vb = sum(v > 0 for v in xa), sum(v > 0 for v in xb)
            if va < 2 and vb < 2:
                continue
            m = GN_RE.search(r.get("Fasta headers", ""))
            gene = m.group(1).upper() if m else ""
            kept.append({
                "pid0": r["Protein IDs"].split(";")[0],
                "gene": gene,
                "va": va,
                "vb": vb,
                "la": [math.log2(v) if v > 0 else np.nan for v in xa],
                "lb": [math.log2(v) if v > 0 else np.nan for v in xb],
            })

    X = np.array([row["la"] + row["lb"] for row in kept], dtype=float)
    va_arr = np.array([row["va"] for row in kept])
    vb_arr = np.array([row["vb"] for row in kept])
    miss_mask = np.isnan(X)
    col_means = np.nanmean(X, axis=0)
    col_sds = np.nanstd(X, axis=0, ddof=1)
    col_q01 = np.nanpercentile(X, 1.0, axis=0)
    n_filt = len(kept)
    n_imp = int(miss_mask.sum())
    universe = sorted(set(row["gene"] for row in kept if row["gene"]))
    u_set = set(universe)
    u_n = len(universe)

    reactome = []
    seen_rid = set()
    with gmt.open(encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            pname, rid = parts[0].strip(), parts[1].strip()
            if not rid or rid in seen_rid:
                continue
            raw_g = set(g.strip().upper() for g in parts[2:] if g.strip())
            if not (10 <= len(raw_g) <= 500):
                continue
            in_u = raw_g & u_set
            if not in_u:
                continue
            seen_rid.add(rid)
            reactome.append((rid, pname, in_u))

    def run_ora(query_genes: set[str]) -> np.ndarray:
        q_n = len(query_genes)
        pvals = np.ones(len(reactome), dtype=float)
        for ti, (_, _, mset) in enumerate(reactome):
            k = len(query_genes & mset)
            if k > 0:
                pvals[ti] = float(stats.hypergeom.sf(k - 1, u_n, len(mset), q_n))
        return bh_adjust(pvals)

    summary_rows = []
    # 1. Complete-case
    cc_mask = ~miss_mask.any(axis=1)
    _, p_cc_l, _ = smyth_eb_moderated_t(X[cc_mask, :na], X[cc_mask, na:])
    sig_cc_l = bh_adjust(p_cc_l) <= 0.05
    summary_rows.append({
        "cohort": "Foll et al. (2018) cSCC (13 vs 6 donors)",
        "method": "Complete-case (na.omit)",
        "test": "limma (Smyth eBayes)",
        "tested_proteins": int(cc_mask.sum()),
        "imputed_cells": 0,
        "mean_sig_proteins": int(sig_cc_l.sum()),
        "min_sig_proteins": int(sig_cc_l.sum()),
        "max_sig_proteins": int(sig_cc_l.sum()),
        "always_pass_100": int(sig_cc_l.sum()),
        "seed_unstable_proteins": 0,
        "mean_human_1to1_fp": "",
        "min_human_1to1_fp": "",
        "max_human_1to1_fp": "",
        "mean_fdp_pct": "",
        "imputed_row_fdp_pct": "",
        "mean_yeast_tp": "",
        "mean_ecoli_tp": "",
        "ecoli_discarded_pct_filtered": "",
        "proteins_discarded_pct_filtered": round(100.0 * (n_filt - int(cc_mask.sum())) / n_filt, 1),
    })

    # 2. Native NA-tolerant limma
    nat_mask = (va_arr >= 1) & (vb_arr >= 1) & ((va_arr + vb_arr) >= 3)
    _, p_nat_l, _ = smyth_eb_moderated_t(X[nat_mask, :na], X[nat_mask, na:])
    sig_nat_l = bh_adjust(p_nat_l) <= 0.05
    summary_rows.append({
        "cohort": "Foll et al. (2018) cSCC (13 vs 6 donors)",
        "method": "Native NA-tolerant (no imputation, va>=1 & vb>=1)",
        "test": "limma (Smyth eBayes)",
        "tested_proteins": int(nat_mask.sum()),
        "imputed_cells": 0,
        "mean_sig_proteins": int(sig_nat_l.sum()),
        "min_sig_proteins": int(sig_nat_l.sum()),
        "max_sig_proteins": int(sig_nat_l.sum()),
        "always_pass_100": int(sig_nat_l.sum()),
        "seed_unstable_proteins": 0,
        "mean_human_1to1_fp": "",
        "min_human_1to1_fp": "",
        "max_human_1to1_fp": "",
        "mean_fdp_pct": "",
        "imputed_row_fdp_pct": "",
        "mean_yeast_tp": "",
        "mean_ecoli_tp": "",
        "ecoli_discarded_pct_filtered": "",
        "proteins_discarded_pct_filtered": round(100.0 * (n_filt - int(nat_mask.sum())) / n_filt, 1),
    })

    # 3. MinDet
    X_md = X.copy()
    for j in range(na + nb):
        X_md[miss_mask[:, j], j] = col_q01[j]
    _, p_md_l, _ = smyth_eb_moderated_t(X_md[:, :na], X_md[:, na:])
    sig_md_l = bh_adjust(p_md_l) <= 0.05
    summary_rows.append({
        "cohort": "Foll et al. (2018) cSCC (13 vs 6 donors)",
        "method": "MinDet (1st percentile)",
        "test": "limma (Smyth eBayes)",
        "tested_proteins": n_filt,
        "imputed_cells": n_imp,
        "mean_sig_proteins": int(sig_md_l.sum()),
        "min_sig_proteins": int(sig_md_l.sum()),
        "max_sig_proteins": int(sig_md_l.sum()),
        "always_pass_100": int(sig_md_l.sum()),
        "seed_unstable_proteins": 0,
        "mean_human_1to1_fp": "",
        "min_human_1to1_fp": "",
        "max_human_1to1_fp": "",
        "mean_fdp_pct": "",
        "imputed_row_fdp_pct": "",
        "mean_yeast_tp": "",
        "mean_ecoli_tp": "",
        "ecoli_discarded_pct_filtered": "",
        "proteins_discarded_pct_filtered": 0.0,
    })

    # 4. Perseus 100 seeds + Reactome Release 99 ORA
    pass_prot = np.zeros(n_filt, dtype=int)
    pass_path = np.zeros(len(reactome), dtype=int)
    min_q_path = np.ones(len(reactome), dtype=float)
    max_q_path = np.zeros(len(reactome), dtype=float)
    seed_sig_counts = []
    path_matrix = np.zeros((len(reactome), n_seeds), dtype=np.int8)

    for s in range(n_seeds):
        rng = np.random.default_rng(202600 + s)
        Xi = X.copy()
        for j in range(na + nb):
            mj = miss_mask[:, j]
            if mj.any():
                Xi[mj, j] = rng.normal(col_means[j] - 1.8 * col_sds[j], 0.3 * col_sds[j], size=int(mj.sum()))
        _, pv, _ = smyth_eb_moderated_t(Xi[:, :na], Xi[:, na:])
        sig = bh_adjust(pv) <= 0.05
        pass_prot += sig.astype(int)
        seed_sig_counts.append(int(sig.sum()))
        q_genes = set(kept[i]["gene"] for i in range(n_filt) if sig[i] and kept[i]["gene"])
        q_ora = run_ora(q_genes)
        psig = q_ora <= 0.05
        pass_path += psig.astype(int)
        path_matrix[:, s] = psig.astype(np.int8)
        min_q_path = np.minimum(min_q_path, q_ora)
        max_q_path = np.maximum(max_q_path, q_ora)

    always_p = int((pass_prot == n_seeds).sum())
    unstable_p = int(((pass_prot > 0) & (pass_prot < n_seeds)).sum())
    core_genes = set(kept[i]["gene"] for i in range(n_filt) if pass_prot[i] == n_seeds and kept[i]["gene"])
    q_core_ora = run_ora(core_genes)

    summary_rows.append({
        "cohort": "Foll et al. (2018) cSCC (13 vs 6 donors)",
        "method": "Perseus (100 seeds, w=0.3, d=1.8)",
        "test": "limma (Smyth eBayes)",
        "tested_proteins": n_filt,
        "imputed_cells": n_imp,
        "mean_sig_proteins": round(float(np.mean(seed_sig_counts)), 1),
        "min_sig_proteins": int(min(seed_sig_counts)),
        "max_sig_proteins": int(max(seed_sig_counts)),
        "always_pass_100": always_p,
        "seed_unstable_proteins": unstable_p,
        "mean_human_1to1_fp": "",
        "min_human_1to1_fp": "",
        "max_human_1to1_fp": "",
        "mean_fdp_pct": "",
        "imputed_row_fdp_pct": "",
        "mean_yeast_tp": "",
        "mean_ecoli_tp": "",
        "ecoli_discarded_pct_filtered": "",
        "proteins_discarded_pct_filtered": 0.0,
    })

    ever_idx = sorted([ti for ti in range(len(reactome)) if pass_path[ti] > 0], key=lambda ti: (-pass_path[ti], min_q_path[ti]))
    path_rows = []
    barcode_rows = []
    for ti in ever_idx:
        rid, pname, mset = reactome[ti]
        path_rows.append({
            "reactome_id": rid,
            "pathway_name": pname,
            "pathway_genes_in_universe": len(mset),
            "perseus_pass_seeds_of_100": int(pass_path[ti]),
            "min_bh_q_across_100_seeds": round(float(min_q_path[ti]), 4),
            "max_bh_q_across_100_seeds": round(float(max_q_path[ti]), 4),
            "seed_0_significant": "Yes" if path_matrix[ti, 0] else "No",
            "seed_3_significant": "Yes" if path_matrix[ti, 3] else "No",
            "invariant_core_167_bh_q": round(float(q_core_ora[ti]), 4),
            "invariant_core_167_significant": "Yes" if q_core_ora[ti] <= 0.05 else "No",
        })
        barcode_rows.append({
            "reactome_id": rid,
            "pathway_name": pname,
            "pass_count": int(pass_path[ti]),
            "min_bh_q": round(float(min_q_path[ti]), 4),
            "core_167_bh_q": round(float(q_core_ora[ti]), 4),
            "seed_bitmap": "".join(str(int(v)) for v in path_matrix[ti].tolist()),
        })

    for out_name, rows_data in (
        ("pathway_seed_flips_summary.csv", path_rows),
        ("pathway_seed_barcode_r99.csv", barcode_rows),
    ):
        with (out_dir / out_name).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_data[0].keys()))
            w.writeheader()
            w.writerows(rows_data)

    return summary_rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce the 100-seed proteomics imputation and Reactome Release 99 pathway stability audit.")
    ap.add_argument("--data-dir", type=Path, required=True, help="Directory containing HYE124 proteinGroups.txt, foll_MaxQuant_Protein_Groups.tabular, and ReactomePathways.gmt")
    ap.add_argument("--out-dir", type=Path, default=Path("results_sanitized"), help="Output directory for sanitized CSV summaries")
    ap.add_argument("--seeds", type=int, default=100, help="Number of Perseus random seeds (default: 100)")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    rows.extend(run_hye124(args.data_dir, args.out_dir, n_seeds=args.seeds))
    rows.extend(run_foll(args.data_dir, args.out_dir, n_seeds=args.seeds))

    s_csv = args.out_dir / "imputation_100seeds_summary.csv"
    with s_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote combined cohort benchmark summary to {s_csv}")


if __name__ == "__main__":
    main()
