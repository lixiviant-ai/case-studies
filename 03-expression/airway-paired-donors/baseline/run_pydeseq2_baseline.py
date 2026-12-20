"""Current-version PyDESeq2 0.7.0 paired airway baseline (default + matched-family + LODO).

Usage:
    python baseline/run_pydeseq2_baseline.py path/to/counts.tsv path/to/metadata.tsv out_dir
"""
from __future__ import annotations
import sys
from pathlib import Path
import pandas as pd
import pydeseq2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def run_fit(counts_df: pd.DataFrame, meta_df: pd.DataFrame, cooks_filter: bool, ind_filter: bool, alpha: float):
    dds = DeseqDataSet(
        counts=counts_df,
        metadata=meta_df,
        design="~donor_id + condition",
        refit_cooks=cooks_filter,
        n_cpus=1,
        quiet=True,
    )
    dds.deseq2()
    stat_res = DeseqStats(
        dds,
        contrast=["condition", "trt", "untrt"],
        alpha=alpha,
        cooks_filter=cooks_filter,
        independent_filter=ind_filter,
        n_cpus=1,
        quiet=True,
    )
    stat_res.summary()
    return stat_res.results_df.copy(), dds


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit("Usage: python run_pydeseq2_baseline.py <counts.tsv> <metadata.tsv> <out_dir>")
    counts_path, meta_path, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)

    raw = pd.read_csv(counts_path, sep="\t", index_col=0)
    meta = pd.read_csv(meta_path, sep="\t").set_index("observation_id").copy()
    assert list(raw.columns) == list(meta.index)
    counts_obs_x_gene = raw.T.astype(int)
    meta["donor_id"] = pd.Categorical(meta["donor_id"], categories=["N052611", "N061011", "N080611", "N61311"])
    meta["condition"] = pd.Categorical(meta["condition"], categories=["untrt", "trt"])

    res_def05, dds_def = run_fit(counts_obs_x_gene, meta, cooks_filter=True, ind_filter=True, alpha=0.05)
    stat_def01 = DeseqStats(
        dds_def, contrast=["condition", "trt", "untrt"], alpha=0.01,
        cooks_filter=True, independent_filter=True, n_cpus=1, quiet=True,
    )
    stat_def01.summary()
    res_def01 = stat_def01.results_df.copy()

    res_matched, _ = run_fit(counts_obs_x_gene, meta, cooks_filter=False, ind_filter=False, alpha=0.05)
    out = pd.DataFrame({
        "gene_id": raw.index,
        "pydeseq2_log2fc": res_matched["log2FoldChange"].values,
        "pydeseq2_p_matched": res_matched["pvalue"].values,
        "pydeseq2_padj_matched": res_matched["padj"].values,
        "pydeseq2_padj_def05": res_def05["padj"].values,
        "pydeseq2_padj_def01": res_def01["padj"].values,
    })
    for drop_d in ["N052611", "N061011", "N080611", "N61311"]:
        m_sub = meta[meta["donor_id"] != drop_d].copy()
        m_sub["donor_id"] = m_sub["donor_id"].cat.remove_unused_categories()
        r_sub, _ = run_fit(counts_obs_x_gene.loc[m_sub.index], m_sub, cooks_filter=False, ind_filter=False, alpha=0.05)
        out[f"pydeseq2_padj_drop_{drop_d}"] = r_sub["padj"].values

    out.to_csv(out_dir / "pydeseq2_baselines_all_genes.csv", index=False)
    print(f"PyDESeq2 {pydeseq2.__version__} complete: 1% matched={(out['pydeseq2_padj_matched']<=0.01).sum()}, default={(out['pydeseq2_padj_def01']<=0.01).sum()}; 5% matched={(out['pydeseq2_padj_matched']<=0.05).sum()}, default={(out['pydeseq2_padj_def05']<=0.05).sum()}")


if __name__ == "__main__":
    main()
