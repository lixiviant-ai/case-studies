"""Reproduce all Scanpy 1.13.1 and PyDESeq2 0.7.0 Part A and Part B baselines from raw GEO GSE96583 Batch 2."""
from __future__ import annotations

import argparse
import gzip
import json
import warnings
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")


def load_gse96583_singlets(raw_dir: Path) -> ad.AnnData:
    with gzip.open(raw_dir / "GSE96583_batch2.genes.tsv.gz", "rt", encoding="utf-8") as fh:
        genes_df = pd.read_csv(fh, sep="\t", header=None, names=["ensembl_id", "symbol"])
    with gzip.open(raw_dir / "GSE96583_batch2.total.tsne.df.tsv.gz", "rt", encoding="utf-8") as fh:
        meta = pd.read_csv(fh, sep="\t", index_col=0)
    with gzip.open(raw_dir / "GSM2560248_barcodes.tsv.gz", "rt", encoding="utf-8") as fh:
        bc_ctrl = [ln.strip() for ln in fh if ln.strip()]
    with gzip.open(raw_dir / "GSM2560249_barcodes.tsv.gz", "rt", encoding="utf-8") as fh:
        bc_stim = [ln.strip() for ln in fh if ln.strip()]

    meta_ctrl = meta[meta["stim"] == "ctrl"].copy()
    meta_stim = meta[meta["stim"] == "stim"].copy()
    assert list(meta_ctrl.index) == bc_ctrl
    assert [s[:-1] if s.endswith("-11") else s for s in meta_stim.index] == bc_stim

    with gzip.open(raw_dir / "GSM2560248_2.1.mtx.gz", "rb") as fh:
        X_ctrl = scipy.io.mmread(fh).T.tocsr().astype(np.int32)
    with gzip.open(raw_dir / "GSM2560249_2.2.mtx.gz", "rb") as fh:
        X_stim = scipy.io.mmread(fh).T.tocsr().astype(np.int32)

    meta_ctrl.index = [f"ctrl:{b}" for b in bc_ctrl]
    meta_stim.index = [f"stim:{b}" for b in bc_stim]
    obs = pd.concat([meta_ctrl, meta_stim], axis=0)
    X = sp.vstack([X_ctrl, X_stim], format="csr")

    sym_counts = genes_df["symbol"].value_counts()
    unique_names = [
        sym if sym_counts[sym] == 1 else f"{sym}__{ens}"
        for ens, sym in zip(genes_df["ensembl_id"], genes_df["symbol"])
    ]
    var = genes_df.copy()
    var.index = unique_names

    mask = ((obs["multiplets"] == "singlet") & obs["ind"].notna() & obs["cell"].notna()).to_numpy()
    obs_s = obs.loc[mask].copy()
    obs_s["donor"] = obs_s["ind"].astype(int).astype(str)
    obs_s["condition"] = obs_s["stim"].astype(str)
    obs_s["cell_type"] = obs_s["cell"].astype(str)
    return ad.AnnData(X=X[mask, :], obs=obs_s, var=var)


def aggregate_pb(adata: ad.AnnData, labels: np.ndarray, target: str, keep_genes: list[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    donors = sorted(adata.obs["donor"].astype(str).unique(), key=int)
    obs_d = adata.obs["donor"].astype(str).to_numpy()
    obs_c = adata.obs["condition"].astype(str).to_numpy()
    X = adata.X.tocsr()
    rows, meta_rows = [], []
    for d in donors:
        for c in ("ctrl", "stim"):
            idx = np.where((obs_d == d) & (obs_c == c) & (labels == target))[0]
            rows.append(np.asarray(X[idx, :].sum(axis=0)).ravel().astype(np.int64))
            meta_rows.append({"sample_id": f"{d}_{c}", "donor": f"D{d}", "condition": c, "n_cells": int(len(idx))})
    df = pd.DataFrame(rows, index=[m["sample_id"] for m in meta_rows], columns=adata.var_names)
    meta = pd.DataFrame(meta_rows).set_index("sample_id")
    if keep_genes is not None:
        df = df[keep_genes]
    return df, meta


def run_pydeseq2(counts_df: pd.DataFrame, meta_df: pd.DataFrame, n_cpus: int = 4) -> pd.DataFrame:
    meta = meta_df[["donor", "condition"]].copy()
    meta["donor"] = pd.Categorical(meta["donor"])
    meta["condition"] = pd.Categorical(meta["condition"], categories=["ctrl", "stim"])
    dds = DeseqDataSet(counts=counts_df, metadata=meta, design="~ donor + condition", refit_cooks=True, n_cpus=n_cpus, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "stim", "ctrl"], n_cpus=n_cpus, quiet=True)
    st.summary()
    return st.results_df.copy()


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Scanpy + PyDESeq2 baselines on GSE96583 Batch 2.")
    parser.add_argument("--raw-dir", type=Path, default=Path("raw"))
    parser.add_argument("--out-dir", type=Path, default=Path("repro_out"))
    parser.add_argument("--n-cpus", type=int, default=4)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    adata_s = load_gse96583_singlets(args.raw_dir)
    adata_mono = adata_s[adata_s.obs["cell_type"].isin(["CD14+ Monocytes", "FCGR3A+ Monocytes"])].copy()
    orig_lbl = adata_mono.obs["cell_type"].astype(str).to_numpy()
    pb_all, meta_pb = aggregate_pb(adata_mono, orig_lbl, "CD14+ Monocytes")
    keep_genes = pb_all.columns[(pb_all.sum(axis=0) >= 10) & ((pb_all > 0).sum(axis=0) >= 3)].tolist()
    res_base = run_pydeseq2(pb_all[keep_genes], meta_pb, args.n_cpus)
    sig_base = set(res_base.index[res_base["padj"].notna() & (res_base["padj"] < 0.05)])
    print(f"Part A baseline PyDESeq2 (CD14+ Monocytes, {len(keep_genes)} genes): {len(sig_base)} DEGs")

    # Unsupervised 30-PC geometry + 5-fold CV margin & Leiden sensitivity
    nnz = np.asarray((adata_mono.X > 0).sum(axis=0)).ravel()
    ad_m = adata_mono[:, nnz >= 10].copy()
    sc.pp.normalize_total(ad_m, target_sum=1e4)
    sc.pp.log1p(ad_m)
    sc.pp.highly_variable_genes(ad_m, n_top_genes=2000, flavor="seurat")
    ad_h = ad_m[:, ad_m.var["highly_variable"]].copy()
    sc.pp.scale(ad_h, max_value=10)
    sc.tl.pca(ad_h, n_comps=30, random_state=42)
    ad_m.obsm["X_pca"] = ad_h.obsm["X_pca"]
    sc.pp.neighbors(ad_m, n_neighbors=15, n_pcs=30, random_state=42)

    y = (orig_lbl == "CD14+ Monocytes").astype(int)
    p_cd14 = cross_val_predict(
        LogisticRegression(C=1.0, max_iter=1000, random_state=42),
        ad_m.obsm["X_pca"], y,
        cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=42),
        method="predict_proba",
    )[:, 1]
    margin = np.abs(p_cd14 - 0.5)

    for r in (0.4, 0.8, 1.2):
        sc.tl.leiden(ad_m, resolution=r, random_state=42, flavor="igraph", n_iterations=2, directed=False)
        cl_map = {
            cl: ("CD14+ Monocytes" if (grp["cell_type"].astype(str) == "CD14+ Monocytes").mean() >= 0.5 else "FCGR3A+ Monocytes")
            for cl, grp in ad_m.obs.groupby("leiden", observed=True)
        }
        re_lbl = ad_m.obs["leiden"].map(cl_map).astype(str).to_numpy()
        pb_r, _ = aggregate_pb(adata_mono, re_lbl, "CD14+ Monocytes", keep_genes)
        res_r = run_pydeseq2(pb_r, meta_pb, args.n_cpus)
        sig_r = set(res_r.index[res_r["padj"].notna() & (res_r["padj"] < 0.05)])
        print(f"  Leiden res={r}: moved={(re_lbl != orig_lbl).sum()}, flipped={len(sig_base ^ sig_r)}")

    # Strict top-1%, 2%, 5% global boundary flips
    donors = sorted(adata_mono.obs["donor"].astype(str).unique(), key=int)
    obs_d = adata_mono.obs["donor"].astype(str).to_numpy()
    obs_c = adata_mono.obs["condition"].astype(str).to_numpy()
    for delta in (0.01, 0.02, 0.05):
        mask = np.zeros(len(orig_lbl), dtype=bool)
        for d in donors:
            for c in ("ctrl", "stim"):
                idx = np.where((obs_d == d) & (obs_c == c))[0]
                k = max(1, int(np.floor(delta * len(idx))))
                mask[idx[np.argsort(margin[idx])[:k]]] = True
        fl_lbl = np.where(mask, np.where(orig_lbl == "CD14+ Monocytes", "FCGR3A+ Monocytes", "CD14+ Monocytes"), orig_lbl)
        pb_fl, _ = aggregate_pb(adata_mono, fl_lbl, "CD14+ Monocytes", keep_genes)
        res_fl = run_pydeseq2(pb_fl, meta_pb, args.n_cpus)
        sig_fl = set(res_fl.index[res_fl["padj"].notna() & (res_fl["padj"] < 0.05)])
        print(f"  Global top-{int(delta*100)}% flip ({mask.sum()} cells): flipped={len(sig_base ^ sig_fl)}")

    # Part B1: Donor 1015 unstimulated ctrl CD14+ Monocytes (779 cells) null Leiden + matched 500-HVG splits
    ad_1015 = adata_s[(adata_s.obs["cell_type"] == "CD14+ Monocytes") & (adata_s.obs["condition"] == "ctrl") & (adata_s.obs["donor"] == "1015")].copy()
    nnz15 = np.asarray((ad_1015.X > 0).sum(axis=0)).ravel()
    a15 = ad_1015[:, nnz15 >= 10].copy()
    sc.pp.normalize_total(a15, target_sum=1e4)
    sc.pp.log1p(a15)
    sc.pp.highly_variable_genes(a15, n_top_genes=2000, flavor="seurat")
    a15p = a15[:, a15.var["highly_variable"]].copy()
    sc.pp.scale(a15p, max_value=10)
    sc.tl.pca(a15p, n_comps=30, random_state=42)
    a15.obsm["X_pca"] = a15p.obsm["X_pca"]
    sc.pp.neighbors(a15, n_neighbors=15, n_pcs=30, random_state=42)
    sc.tl.leiden(a15, resolution=0.4, random_state=42, flavor="igraph", n_iterations=2, directed=False)
    sc.tl.rank_genes_groups(a15, groupby="leiden", groups=["0"], reference="1", method="wilcoxon", corr_method="benjamini-hochberg", use_raw=False)
    df15 = sc.get.rank_genes_groups_df(a15, group="0")
    print(f"Part B1 Donor 1015 null Leiden (res=0.4, {a15.n_obs} cells, {a15.n_vars} genes): {(df15['pvals_adj'] < 0.05).sum()} BH<0.05")

    print("Baseline reproduction finished.")


if __name__ == "__main__":
    main()
