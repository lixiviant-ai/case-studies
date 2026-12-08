# Data Provenance & Attribution

## Source Dataset

- **Dataset:** Mouse gastrulation erythroid lineage (`scvelo.datasets.gastrulation_erythroid()`)
- **Primary publication:** Blanca Pijuan-Sala, Jonathan A. Griffiths, Carolina Guibentif, Tom W. Hiscock, Wajid Jawaid, Fernando J. Calero-Nieto, Carla Mulas, Ximena Ibarra-Soria, Richard C. V. Tyser, Debbie Lee Lian Ho, Wolf Reik, Shankar Srinivas, Benjamin D. Simons, Jennifer Nichols, John C. Marioni & Berthold Göttgens, "A single-cell molecular map of mouse gastrulation and early organogenesis," *Nature* **566**, 490–495 (2019). DOI: `10.1038/s41586-019-0933-9`.
- **MURK gene characterization & erythroid velocity analysis:** Melania Barile, Ivan Imaz-Rosshandler, Isabella Inzani, Shila Ghazanfar, Jennifer Nichols, John C. Marioni, Carolina Guibentif & Berthold Göttgens, "Coordinated changes in gene expression kinetics underlie both mouse and human erythroid maturation," *Genome Biology* **22**, 197 (2021). DOI: `10.1186/s13059-021-02414-y`.
- **Method baseline:** Volker Bergen, Marius Lange, Stefan Peidli, F. Alexander Wolf & Fabian J. Theis, "Generalizing RNA velocity to transient cell states through dynamical modeling," *Nature Biotechnology* **38**, 1408–1414 (2020). DOI: `10.1038/s41587-020-0591-3`.
- **Public accessions:** ArrayExpress `E-MTAB-6967` / ENA `PRJEB28586` / GEO `GSE87038` (distributed as `erythroid_lineage.h5ad` via `scvelo.datasets.gastrulation_erythroid()`).
- **License:** Creative Commons Attribution 4.0 International (**CC BY 4.0**).

## Raw File Integrity & Cohort Dimensions

- **Downloaded file:** `erythroid_lineage.h5ad` (`485.76 MB`)
- **SHA-256:** `0af49504137dc8dc930a19e3534243a121da1ddddbe28ebc5fab0470294d60d4`
- **Matrix shape:** `9,815` cells × `53,801` genes (unique cell barcodes and gene symbols)
- **Raw count layers verified:** `layers/unspliced` (`4,482,102` nonzero entries, exact nonnegative integers `1` to `120`) and `layers/spliced` (`27,354,755` nonzero entries, exact nonnegative integers `1` to `4,855`).
- **Physical embryonic harvest stages (`obs['stage']`):** `E7.0` (`43`), `E7.25` (`65`), `E7.5` (`471`), `E7.75` (`1,709`), `E8.0` (`2,811`), `E8.25` (`1,695`), `E8.5` (`3,021`).
- **Annotated lineage cell types (`obs['celltype']`):** `Blood progenitors 1` (`623`), `Blood progenitors 2` (`2,460`), `Erythroid1` (`2,929`), `Erythroid2` (`1,106`), `Erythroid3` (`2,697`).
- **Barile et al. MURK genes (`var['MURK_gene'] == True`):** `89` genes in the full dataset (`68` inside the top `2,000` highly variable genes selected by `scVelo`).

## Software & Audit Configuration

- **Baseline environment:** Python `3.11.0`, `scvelo==0.3.4`, `scanpy==1.10.4`, `anndata==0.11.4`, `numpy==1.26.4`, `scipy==1.13.1`, `pandas==2.3.3`.
- **Lixiviant workflow:** [`expression.kinetics.velocity-audit`](https://lixiviant.ai/docs/modules/expression/kinetics-velocity-audit/) executed on untouched raw integer `layers/unspliced` and `layers/spliced` counts across all `569` target genes (union of `450` dynamical velocity genes, `299` stochastic velocity genes, and `89` MURK genes), partitioned into two compliant batches (`300` and `269` target genes; each under the `4,000,000` target-cell pair limit).
- **Sanitization policy:** All derived CSV and JSON tables in `data/` are human-readable summaries of public counts, baseline metrics, and documented workflow outcomes (`IDENTIFIED_ORIENTATION`, `INCONCLUSIVE`, `MODEL_INCONSISTENT`, `ALIASED`, `ONE_ADDITIONAL_ROW_RESTORES_OPERATOR_RANK`). Raw service output files are omitted.
