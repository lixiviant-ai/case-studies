# Dataset Provenance and Licensing

## Primary Sources

1. **Original Perturb-seq Screen:** Replogle, J. M., Saunders, R. A., Pogson, A. N., et al. *Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq*. *Cell* 185, 2559–2575.e28 (2022). DOI: [10.1016/j.cell.2022.05.013](https://doi.org/10.1016/j.cell.2022.05.013). Figshare Plus dataset [20029387](https://figshare.com/articles/dataset/20029387) (v1, DOI [10.25452/figshare.plus.20029387.v1](https://doi.org/10.25452/figshare.plus.20029387.v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). The genome-scale RPE1 CRISPRi library uses dual-sgRNA constructs. The full unsubsetted Figshare raw single-cell file (`rpe1_raw_singlecell_01.h5ad`, 8.70 GB / 8.10 GiB) exceeds the 1.5 GiB Standard Compute H5AD ceiling and belongs to the Enterprise Atlas Lane.
2. **Processed Medium-Gene H5AD Benchmark File:** Lederer, A. R., Leonardi, M., Talamanca, L., et al. *Statistical inference with a manifold-constrained RNA velocity model uncovers cell cycle speed modulations*. *Nature Methods* 21, 2271–2286 (2024). DOI: [10.1038/s41592-024-02471-8](https://doi.org/10.1038/s41592-024-02471-8). Deposited on Zenodo record [12517650](https://zenodo.org/records/12517650) (v1, 29 July 2024, DOI [10.5281/zenodo.12517650](https://doi.org/10.5281/zenodo.12517650), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Direct archive link: [Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz](https://zenodo.org/records/12517650/files/Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz?download=1).

## External Source File Checksums (Not Redistributed Here)

The raw H5AD and gzip archive remain hosted at Zenodo (`staged_publicly: false` in `sha256_manifest.json`). All 22 derived summary CSV/JSON files in this repository are new sanitized tables derived from the unmodified H5AD below:

| File | Bytes | Digest |
| :--- | ---: | :--- |
| `Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz` | 72,192,984 | MD5 `82e81c6f724956c75207baccf4647dac` |
| Same gzip archive | 72,192,984 | SHA-256 `b57b033362729d1519e8bc75132054a423821e69360ba062dd53edc40e23da20` |
| Decompressed H5AD (`screen.h5ad`) | 473,263,093 | SHA-256 `01e32f0397df72279b6a5798e2683b29e8f2e2d9d3afed134834283deb0ab4f4` |

## Cohort Dimensions and Data-Structure Notes

- **Dimensions:** 167,119 cells (11,485 non-targeting controls across 113 dual-sgRNA constructs; 155,634 perturbed cells across 985 target genes), 120 readout genes (`var`), 56 GEM groups (`obs.gem_group`).
- **Count layers:** Root `X` is identical to `layers/spliced`; `layers/matrix` exceeds `layers/spliced + layers/unspliced` because it also retains ambiguous counts. Calibration tables report both `X` and `layers/matrix`.
- **Upstream `is_real_KO_*` filtering:** Upstream preprocessing zeroes target-gene counts for all 16 targets present in the 120-gene readout panel, which confounds G2/M cell-cycle genes (`NTC[TACC3 == 0]` G1 55.79% exceeds `TACC3_KO` 38.64%; `RCC1_KO` 79.6% exceeds `NTC[RCC1 == 0]` 38.0%). Unbiased positive controls therefore use non-panel targets (`in_var_panel == 0`).
- **License and verification:** Creative Commons Attribution 4.0 International (CC BY 4.0) permits reuse and commercial redistribution with attribution. Every citation DOI and author roster (13/13) was verified via Crossref and DataCite REST APIs (`citations_verified.json`), and all 22 sanitized tables are hashed in `sha256_manifest.json` and checked by `verify_rpe1_eligibility.py`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/rpe1-guide-eligibility/
- **Lixiviant Workflows:**
  - `perturb.analyze-screen.v1`: https://lixiviant.ai/docs/modules/perturb-seq/analyze-screen/
  - `perturb.audit-guides.v1`: https://lixiviant.ai/docs/modules/perturb-seq/audit-guides/
  - `perturb.plan-assay.v1`: https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/
- **Lixiviant Platform & Agent Tools:** [Workflows catalog](https://lixiviant.ai/workflows), [MCP overview](https://lixiviant.ai/mcp), [MCP documentation](https://lixiviant.ai/docs/mcp/)
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/02-perturb-seq/rpe1-guide-eligibility
- **Upstream Baseline Tools:** [Scanpy](https://scanpy.readthedocs.io/) v1.13.1, [AnnData](https://anndata.readthedocs.io/) v0.14.0, [PyDESeq2](https://pydeseq2.readthedocs.io/) v0.7.0, [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html) v1.54.2, [statsmodels](https://www.statsmodels.org/) v0.15.0, [pertpy](https://pertpy.readthedocs.io/) v1.6.0, [SCEPTRE](https://github.com/Katsevich-Lab/sceptre) v0.10.3, [Seurat](https://satijalab.org/seurat/) v6.0.1
- **Primary Dataset & License:** Replogle et al. (*Cell* 185, 2559–2575.e28, 2022; [doi:10.1016/j.cell.2022.05.013](https://doi.org/10.1016/j.cell.2022.05.013); Figshare [20029387](https://figshare.com/articles/dataset/20029387), [doi:10.25452/figshare.plus.20029387.v1](https://doi.org/10.25452/figshare.plus.20029387.v1)); Lederer & La Manno (*Nature Methods* 21, 2271–2286, 2024; [doi:10.1038/s41592-024-02471-8](https://doi.org/10.1038/s41592-024-02471-8); Zenodo [12517650](https://zenodo.org/records/12517650) v1, [doi:10.5281/zenodo.12517650](https://doi.org/10.5281/zenodo.12517650), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
