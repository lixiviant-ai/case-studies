# Data Provenance & Licensing

## Primary Empirical Dataset

- **Study:** Kang, H. M., Subramaniam, M., Targ, S., Nguyen, M., Maliskova, L., McCarthy, E., Wan, E., Wong, S., Byrnes, L., Lanata, C. M., Gate, R. E., Mostafavi, S., Marson, A., Zaitlen, N., Criswell, L. A., & Ye, C. J. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology*, 36(1), 89–94. https://doi.org/10.1038/nbt.4042
- **Repository & Accession:** NCBI Gene Expression Omnibus (GEO), Series [`GSE96583`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), Batch 2 (`GSM2560248` unstimulated control PBMCs; `GSM2560249` IFN-beta stimulated PBMCs across 8 paired SLE donors: `101, 107, 1015, 1016, 1039, 1244, 1256, 1488`).
- **Access & Redistribution Policy:** Raw 10x Genomics Matrix Market files and per-cell metadata are publicly accessible without restriction through NCBI GEO. Raw matrices are not redistributed in this repository; use `scripts/01_fetch_gse96583.py` to download the official files and verify all six SHA-256 digests below.

## Verified Official GEO Batch 2 Files

| File | Bytes | SHA-256 |
|---|---:|---|
| `GSE96583_batch2.genes.tsv.gz` | 277,054 | `1736b1ef99a6a4d6833c7c8e62e1e08a725128a1d7c47d972e45f503aa3d5c0b` |
| `GSE96583_batch2.total.tsne.df.tsv.gz` | 756,342 | `c29bbef5262e1869b4e5a23e7b6a1cb7a2998e54ab008b1cf3b628c1df51e439` |
| `GSM2560248_2.1.mtx.gz` | 28,539,803 | `9c0c806a5f00d07625bd4c97aa0be6305a0b33e9305db4bf14568e82ad933603` |
| `GSM2560248_barcodes.tsv.gz` | 109,593 | `a49711bc4f854d77aa9914e6b4cf27d9c6e2f90e38834b801be8b3d12082975a` |
| `GSM2560249_2.2.mtx.gz` | 29,129,574 | `171d53b27e9727cf88318c2e0f54607855606e98952e81b8e858380e8f5c7995` |
| `GSM2560249_barcodes.tsv.gz` | 108,337 | `962779964da16a5e035e1365f43c3568a9b7183c59570419866758068443d321` |

## Barcode & Cohort Alignment Notes

- `GSM2560248` (`14,619` ctrl barcodes) and `GSM2560249` (`14,446` stim barcodes) sum to `29,065` droplets, matching the `29,065` rows of `GSE96583_batch2.total.tsne.df.tsv.gz` in exact positional order (`313` barcode strings appear in both 10x lanes and carry an R `rbind` `-11` suffix in the published metadata `stim` block; our preparation script normalizes those `313` suffixes, asserts 100% positional match, and assigns lane-prefixed IDs `ctrl:<barcode>` / `stim:<barcode>`).
- Filtering to `multiplets == "singlet"` with non-missing donor (`ind`) and cell-type (`cell`) yields `24,673` singlets across 8 paired donors, including `5,385` `CD14+ Monocytes` (`2,785` ctrl, `2,600` stim) and `1,599` `FCGR3A+ Monocytes` (`739` ctrl, `860` stim; `6,984` total monocyte singlets).
- Derived small summary tables and the `16 x 10,029` integer donor-by-condition pseudobulk matrices in `results/` are provided strictly to enable rapid local verification of the documented boundary-cell flips.

## Software Versions Used

- Python `3.13`: `Scanpy 1.13.1`, `PyDESeq2 0.7.0`, `leidenalg 0.12.0`, `igraph 1.0.0`, `anndata 0.14.0`, `scikit-learn 1.10.0`, `statsmodels 0.15.0`, `scipy 1.18.1`, `pandas 3.1.2`, `numpy 2.5.5`.
- R `4.6.2`: `DESeq2 1.54.1`, `Seurat 6.0.1` (`SeuratObject 5.4.0`, `presto 1.1.0`).
