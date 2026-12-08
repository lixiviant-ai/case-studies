#!/usr/bin/env python3
"""Reproduce the scVelo stochastic & dynamical baselines on mouse gastrulation erythroid data.

Requires: python>=3.10, scvelo==0.3.4, scanpy==1.10.4, anndata==0.11.4, numpy<2, scipy, pandas.
Downloads the public CC BY 4.0 gastrulation erythroid dataset (9,815 cells x 53,801 genes)
from Pijuan-Sala et al. (Nature 2019; E-MTAB-6967) / Barile et al. (Genome Biology 2021)
via scvelo.datasets.gastrulation_erythroid().
"""
from __future__ import annotations

import os
import matplotlib

os.environ["MPLBACKEND"] = "Agg"
matplotlib.use("Agg")

import numpy as np
import scanpy as sc
import scvelo as scv
from scipy.stats import spearmanr

STAGE_DAY = {
    "E7.0": 7.0,
    "E7.25": 7.25,
    "E7.5": 7.5,
    "E7.75": 7.75,
    "E8.0": 8.0,
    "E8.25": 8.25,
    "E8.5": 8.5,
}
CT_ORDER = {
    "Blood progenitors 1": 0,
    "Blood progenitors 2": 1,
    "Erythroid1": 2,
    "Erythroid2": 3,
    "Erythroid3": 4,
}


def main() -> None:
    adata = scv.datasets.gastrulation_erythroid()
    print(f"Loaded gastrulation_erythroid: {adata.shape}")

    # Standard scVelo preprocessing (2,000 HVGs, 30 PCs, 30 neighbors)
    ad = adata.copy()
    scv.pp.filter_and_normalize(ad, min_shared_counts=20, n_top_genes=2000)
    sc.pp.pca(ad, n_comps=30)
    sc.pp.neighbors(ad, n_neighbors=30, n_pcs=30, transformer="sklearn")
    scv.pp.moments(ad, n_pcs=30, n_neighbors=30)

    stage_day = ad.obs["stage"].astype(str).map(STAGE_DAY).to_numpy()
    ct_ord = ad.obs["celltype"].astype(str).map(CT_ORDER).to_numpy()
    ery_mask = ad.obs["celltype"].isin(["Erythroid1", "Erythroid2", "Erythroid3"]).to_numpy()

    # Mode A: Stochastic
    ad_s = ad.copy()
    scv.tl.velocity(ad_s, mode="stochastic")
    scv.tl.velocity_graph(ad_s, n_jobs=1)
    scv.tl.velocity_confidence(ad_s)
    scv.tl.velocity_pseudotime(ad_s)
    rho_s_all = spearmanr(stage_day, ad_s.obs["velocity_pseudotime"]).statistic
    rho_s_ery = spearmanr(stage_day[ery_mask], ad_s.obs["velocity_pseudotime"].to_numpy()[ery_mask]).statistic
    print(f"Stochastic: rho(stage, all) = {rho_s_all:+.4f}, rho(stage, Ery1-3) = {rho_s_ery:+.4f}")

    # Mode B: Dynamical EM
    ad_d = ad.copy()
    scv.tl.recover_dynamics(ad_d, n_jobs=1)
    scv.tl.velocity(ad_d, mode="dynamical")
    scv.tl.velocity_graph(ad_d, n_jobs=1)
    scv.tl.velocity_confidence(ad_d)
    scv.tl.latent_time(ad_d)
    lt = ad_d.obs["latent_time"].to_numpy()
    conf = ad_d.obs["velocity_confidence"].to_numpy()
    hi = conf >= 0.85
    print(f"Dynamical:  rho(stage, all) = {spearmanr(stage_day, lt).statistic:+.4f}")
    print(f"Dynamical:  rho(stage, Ery1-3) = {spearmanr(stage_day[ery_mask], lt[ery_mask]).statistic:+.4f}")
    print(f"Dynamical:  rho(celltype, all) = {spearmanr(ct_ord, lt).statistic:+.4f}")
    print(f"Dynamical:  mean confidence = {conf.mean():.4f}, frac >= 0.85 = {hi.mean():.4f} ({int(hi.sum())} cells)")
    print(f"Dynamical:  rho(stage, conf >= 0.85) = {spearmanr(stage_day[hi], lt[hi]).statistic:+.4f}")


if __name__ == "__main__":
    main()
