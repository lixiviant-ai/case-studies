#!/usr/bin/env python3
"""Reproduce the default PyDESeq2 0.7.0 baselines on airway, pasilla, and Bottomly.

Downloads the official public count tables (or reads cached copies in --data-dir),
verifies SHA-256 checksums, runs strict default PyDESeq2 0.7.0 (Python >= 3.12),
and writes a clean baseline summary CSV to --out-dir.
"""
from __future__ import annotations

import argparse
import hashlib
import tarfile
import urllib.request
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pydeseq2
import rdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

SOURCES = {
    "airway_bioc.tar.gz": (
        "https://bioconductor.org/packages/3.22/data/experiment/src/contrib/airway_1.30.0.tar.gz",
        "78f2179b25983313d5450876236f92b58c10d0845d62b7a832329e32c871cad1",
    ),
    "pasilla_bioc.tar.gz": (
        "https://bioconductor.org/packages/3.22/data/experiment/src/contrib/pasilla_1.38.0.tar.gz",
        "93be1de35f1ae2415273eaa6f001006d40683435e491b23a62cb2071a6faae4c",
    ),
    "bottomly_count_table.txt": (
        "http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt",
        "0a806262af4379fabde0819c80cedc367421b0da18afbdfa0ec0670cb81362e8",
    ),
    "bottomly_phenodata.txt": (
        "http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt",
        "e740f7e06741cc79feb87d68a9d85e435c4ad89ef1ff02112c4f8b70aa9af6ad",
    ),
}


def fetch_and_verify(data_dir: Path) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    for fname, (url, expected_sha) in SOURCES.items():
        dst = data_dir / fname
        if not dst.exists():
            print(f"Downloading {fname} ...")
            urllib.request.urlretrieve(url, dst)
        got = hashlib.sha256(dst.read_bytes()).hexdigest().lower()
        if got != expected_sha:
            raise RuntimeError(f"SHA-256 mismatch for {fname}: got {got}, expected {expected_sha}")
        print(f"Verified {fname} ({got[:16]}...)")


def load_airway(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    rdata_p = data_dir / "airway.RData"
    meta_p = data_dir / "sample_table.csv"
    if not (rdata_p.exists() and meta_p.exists()):
        with tarfile.open(data_dir / "airway_bioc.tar.gz", "r:gz") as tar:
            for m in tar.getmembers():
                if m.name.endswith("/data/airway.RData"):
                    rdata_p.write_bytes(tar.extractfile(m).read())
                elif m.name.endswith("/extdata/sample_table.csv"):
                    meta_p.write_bytes(tar.extractfile(m).read())
    parsed = rdata.conversion.convert(rdata.parser.parse_file(str(rdata_p)))
    se = parsed["airway"]
    counts = pd.DataFrame(
        np.asarray(se.assays.data.listData["counts"], dtype=np.int64),
        index=[str(x) for x in se.rowRanges.partitioning.NAMES],
        columns=[str(x) for x in se.colData.rownames],
    )
    meta = pd.read_csv(meta_p).set_index("Run").loc[counts.columns, ["cell", "dex"]].copy()
    meta["dex"] = pd.Categorical(meta["dex"], categories=["untrt", "trt"])
    meta["cell"] = pd.Categorical(meta["cell"], categories=["N052611", "N061011", "N080611", "N61311"])
    return counts, meta


def load_pasilla(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    cnt_p = data_dir / "pasilla_gene_counts.tsv"
    ann_p = data_dir / "pasilla_sample_annotation.csv"
    if not (cnt_p.exists() and ann_p.exists()):
        with tarfile.open(data_dir / "pasilla_bioc.tar.gz", "r:gz") as tar:
            for m in tar.getmembers():
                if m.name.endswith("pasilla_gene_counts.tsv"):
                    cnt_p.write_bytes(tar.extractfile(m).read())
                elif m.name.endswith("pasilla_sample_annotation.csv"):
                    ann_p.write_bytes(tar.extractfile(m).read())
    counts = pd.read_csv(cnt_p, sep="\t", index_col=0)
    meta = pd.read_csv(ann_p)
    meta["sample_id"] = meta["file"].str.replace("fb$", "", regex=True)
    meta = meta.set_index("sample_id").loc[counts.columns]
    meta["condition"] = pd.Categorical(meta["condition"], categories=["untreated", "treated"])
    return counts.loc[counts.sum(axis=1) >= 10], meta


def load_bottomly(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    counts = pd.read_csv(data_dir / "bottomly_count_table.txt", sep="\t", index_col=0)
    meta = pd.read_csv(data_dir / "bottomly_phenodata.txt", sep=" ").set_index("sample.id").loc[counts.columns]
    meta["strain"] = pd.Categorical(meta["strain"], categories=["C57BL/6J", "DBA/2J"])
    meta["experiment"] = meta["experiment.number"].astype(str)
    return counts.loc[counts.sum(axis=1) >= 10], meta


def run_one(name: str, counts_gxs: pd.DataFrame, meta: pd.DataFrame, design: str, contrast: list[str], coeff: str, n_cpus: int) -> dict:
    inf = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(counts=counts_gxs.T.loc[meta.index].astype(int), metadata=meta, design=design, refit_cooks=True, inference=inf, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=contrast, alpha=0.05, inference=inf, quiet=True)
    st.summary()
    unsh = st.results_df.copy()
    st.lfc_shrink(coeff=coeff, adapt=True)
    sh = st.results_df.copy()
    sig = (unsh["padj"] < 0.05).fillna(False)
    comp = sig & (sh["log2FoldChange"].abs() >= 1.0)
    return {
        "dataset": name,
        "pydeseq2_version": pydeseq2.__version__,
        "genes_tested": int(counts_gxs.shape[0]),
        "sig_bh05": int(sig.sum()),
        "sig_bh05_abs_shlfc_ge1": int(comp.sum()),
        "gw_at_1e8": int((dds.var["genewise_dispersions"] <= 1e-8 * 1.01).sum()),
        "map_non_converged": int((~dds.var["_MAP_converged"].astype(bool)).sum()),
        "prior_disp_var": round(float(dds.uns["prior_disp_var"].item()), 6),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path("./public_data"))
    ap.add_argument("--out-dir", type=Path, default=Path("./baseline_out"))
    ap.add_argument("--cpus", type=int, default=4)
    args = ap.parse_args()

    fetch_and_verify(args.data_dir)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    air_full, air_meta = load_airway(args.data_dir)
    air_16k = air_full.loc[(air_full >= 10).sum(axis=1) >= 4]
    pas_c, pas_m = load_pasilla(args.data_dir)
    bot_c, bot_m = load_bottomly(args.data_dir)

    rows = [
        run_one("airway_16139", air_16k, air_meta, "~ cell + dex", ["dex", "trt", "untrt"], "dex[T.trt]", args.cpus),
        run_one("pasilla_9921", pas_c, pas_m, "~ type + condition", ["condition", "treated", "untreated"], "condition[T.treated]", args.cpus),
        run_one("bottomly_11870", bot_c, bot_m, "~ experiment + strain", ["strain", "DBA/2J", "C57BL/6J"], "strain[T.DBA/2J]", args.cpus),
    ]
    df = pd.DataFrame(rows)
    df.to_csv(args.out_dir / "baseline_summary.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
