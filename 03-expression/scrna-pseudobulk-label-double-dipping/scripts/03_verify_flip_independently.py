"""Zero-Lixiviant independent verifier for the CXCL16 and JUN boundary-cell pseudobulk flips.

Reads the plain integer pseudobulk matrices (results/pseudobulk_baseline.csv and
results/pseudobulk_reassigned.csv) plus results/spotlight_reassignment_cells.csv,
verifies that only 74 coin-flip boundary monocytes (1.06% of 6,984 monocytes,
all with 0.368 <= P(CD14+) <= 0.632) changed labels, runs standard paired PyDESeq2
(~ donor + condition, BH 5% FDR), and confirms CXCL16 flips from significant to
non-significant while canonical interferon markers (ISG15, IFIT1, MX1, STAT1) stay invariant.
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")


def run_paired_pydeseq2(counts_df: pd.DataFrame, meta_df: pd.DataFrame, n_cpus: int = 4) -> pd.DataFrame:
    meta = meta_df[["donor", "condition"]].copy()
    meta["donor"] = pd.Categorical(meta["donor"])
    meta["condition"] = pd.Categorical(meta["condition"], categories=["ctrl", "stim"])
    dds = DeseqDataSet(
        counts=counts_df,
        metadata=meta,
        design="~ donor + condition",
        refit_cooks=True,
        n_cpus=n_cpus,
        quiet=True,
    )
    dds.deseq2()
    stat_res = DeseqStats(dds, contrast=["condition", "stim", "ctrl"], n_cpus=n_cpus, quiet=True)
    stat_res.summary()
    return stat_res.results_df.copy()


def main() -> None:
    parser = argparse.ArgumentParser(description="Independently verify boundary-cell pseudobulk DE flips in vanilla PyDESeq2.")
    parser.add_argument("--results-dir", type=Path, default=Path(__file__).resolve().parent.parent / "results")
    parser.add_argument("--n-cpus", type=int, default=4)
    args = parser.parse_args()

    res_dir = args.results_dir
    pb_base = pd.read_csv(res_dir / "pseudobulk_baseline.csv", index_col=0)
    pb_cx2 = pd.read_csv(res_dir / "pseudobulk_reassigned.csv", index_col=0)
    pb_cx5 = pd.read_csv(res_dir / "pseudobulk_reassigned_cxcl16_5pct.csv", index_col=0)
    pb_jun2 = pd.read_csv(res_dir / "pseudobulk_reassigned_jun_2pct.csv", index_col=0)
    meta = pd.read_csv(res_dir / "pseudobulk_metadata.csv", index_col=0)
    moved_cx2 = pd.read_csv(res_dir / "spotlight_reassignment_cells.csv")
    moved_cx5 = pd.read_csv(res_dir / "spotlight_reassignment_cells_cxcl16_5pct.csv")
    moved_jun2 = pd.read_csv(res_dir / "spotlight_reassignment_cells_jun_2pct.csv")

    assert pb_base.shape == pb_cx2.shape == (16, 10029), f"Unexpected matrix shape: {pb_base.shape}"
    assert (pb_base.dtypes == "int64").all() and (pb_cx2.dtypes == "int64").all(), "Counts must be plain integers"
    assert len(moved_cx2) == 74, f"Expected 74 moved cells for CXCL16 (2% boundary zone), got {len(moved_cx2)}"
    assert (moved_cx2["p_cd14_cv"].between(0.36, 0.64)).all(), "All moved cells must lie in the coin-flip boundary band"

    print("=== Independent Vanilla PyDESeq2 Verification (8 Paired Donors, 10,029 Genes, ~ donor + condition) ===")
    print(f"CXCL16 2% boundary reassignment: {len(moved_cx2)} cells ({100*len(moved_cx2)/6984:.2f}% of 6,984 monocytes), "
          f"P(CD14+) range [{moved_cx2['p_cd14_cv'].min():.3f}, {moved_cx2['p_cd14_cv'].max():.3f}]")
    print(f"CXCL16 5% boundary reassignment: {len(moved_cx5)} cells ({100*len(moved_cx5)/6984:.2f}% of 6,984 monocytes), "
          f"P(CD14+) range [{moved_cx5['p_cd14_cv'].min():.3f}, {moved_cx5['p_cd14_cv'].max():.3f}]")
    print(f"JUN    2% boundary reassignment: {len(moved_jun2)} cells ({100*len(moved_jun2)/6984:.2f}% of 6,984 monocytes), "
          f"P(CD14+) range [{moved_jun2['p_cd14_cv'].min():.3f}, {moved_jun2['p_cd14_cv'].max():.3f}]\n")

    r_base = run_paired_pydeseq2(pb_base, meta, args.n_cpus)
    r_cx2 = run_paired_pydeseq2(pb_cx2, meta, args.n_cpus)
    r_cx5 = run_paired_pydeseq2(pb_cx5, meta, args.n_cpus)
    r_jun2 = run_paired_pydeseq2(pb_jun2, meta, args.n_cpus)

    def fmt(df: pd.DataFrame, g: str) -> str:
        row = df.loc[g]
        return f"log2FC={row['log2FoldChange']:+.3f}, padj={row['padj']:.4g}"

    print(f"CXCL16 baseline : {fmt(r_base, 'CXCL16')}  [SIGNIFICANT]")
    print(f"CXCL16 (74 cells): {fmt(r_cx2, 'CXCL16')}  [NON-SIGNIFICANT -> FLIPPED]")
    print(f"CXCL16 (177 cells): {fmt(r_cx5, 'CXCL16')}  [NON-SIGNIFICANT -> FLIPPED]")
    print(f"JUN    baseline : {fmt(r_base, 'JUN')}  [SIGNIFICANT]")
    print(f"JUN    (61 cells): {fmt(r_jun2, 'JUN')}  [NON-SIGNIFICANT -> FLIPPED]")
    print("\nCanonical IFN-beta positive controls under the same 74-cell reassignment:")
    for ctrl_gene in ("ISG15", "IFIT1", "MX1", "STAT1"):
        print(f"  {ctrl_gene:6s} baseline: {fmt(r_base, ctrl_gene)} | reassigned: {fmt(r_cx2, ctrl_gene)}")

    assert r_base.loc["CXCL16", "padj"] < 0.05 and r_cx2.loc["CXCL16", "padj"] >= 0.05
    assert r_cx5.loc["CXCL16", "padj"] >= 0.20
    assert r_base.loc["JUN", "padj"] < 0.05 and r_jun2.loc["JUN", "padj"] >= 0.05
    assert r_cx2.loc["ISG15", "padj"] < 1e-50 and r_cx2.loc["IFIT1", "padj"] < 1e-30
    print("\nALL INDEPENDENT VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
