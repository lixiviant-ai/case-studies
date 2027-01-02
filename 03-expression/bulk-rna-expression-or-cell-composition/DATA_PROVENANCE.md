# Data Provenance and Artifact Ledger

**Canonical analysis:** [https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/](https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/)  
**Primary Lixiviant workflow:** [`expression.audit.bulk` v1](https://lixiviant.ai/docs/modules/expression/audit-bulk/) ([quote guide](https://lixiviant.ai/docs/quotes/), [MCP docs](https://lixiviant.ai/docs/mcp/))

Zero raw upstream matrices (`GSE107011_Processed_data_TPM.txt.gz` or `TIL10_signature.txt`) are redistributed in this companion. Every staged file is either an authored script, a small derived summary table, a synthetic count fixture generated deterministically by `count_demo.py`, or a dark-plate figure rendered directly from staged CSVs.

## Upstream external sources (`sources.csv`)

| Source | Citation & DOI | Pinned retrieval URL | Verified SHA-256 | Reuse terms |
|---|---|---|---|---|
| Sorted immune RNA-seq & PBMCs (`GSE107011`) | Monaco et al. (2019), *Cell Reports* 26(6):1627-1640.e7, [10.1016/j.celrep.2019.01.041](https://doi.org/10.1016/j.celrep.2019.01.041) | [NCBI GEO GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011) (`GSE107011_Processed_data_TPM.txt.gz`) | `8c4abbdd4a118a051e7ef8ef4858568a3e67e60135733b06dab80b430efc1eb9` | Article CC BY 4.0; deposited GEO matrix governed by [NCBI GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) |
| quanTIseq TIL10 signature (`TIL10_signature.txt`) | Finotello et al. (2019), *Genome Medicine* 11(1):34, [10.1186/s13073-019-0638-6](https://doi.org/10.1186/s13073-019-0638-6) | [Pinned `immunedeconv` commit `b3fce49b`](https://github.com/omnideconv/immunedeconv/blob/b3fce49bb27b5ae14127e98d94ec95b75b57f94b/inst/extdata/quantiseq/TIL10_signature.txt) | `76aababc370c143705ee895f094a45eb168b87b10f30783bdcedbe4c4c0fecf9` | Article CC BY 4.0; [quanTIseq](https://icbi.i-med.ac.at/software/quantiseq/doc/) BSD 3-Clause; `omnideconv/immunedeconv` wrapper GPL-2+ |

Companion Python and R code is released under the MIT License; canonical article prose and dark-plate figures are released under CC BY 4.0.

## Preprocessing and synthetic generation rules

- **`GSE107011` endogenous TPM scaling (`study.py`, `results/scale.csv`):** Starts from 58,311 rows × 127 sample columns (114 sorted immune profiles + 13 observed PBMCs). Drops 92 `ERCC-` spike-in rows first and rescales the remaining 58,219 human feature rows in every sample column to sum to 1,000,000 endogenous TPM. Perturbations on `CD8A` (`ENSG00000153563.15`) are compensated proportionally across non-panel, non-target rows to keep every profile sum fixed at one million.
- **Leave-one-donor-out 24-gene panels (`results/panel.csv`, `results/intervals.csv`, `results/conflicts.csv`):** Across the 4 donors (`9JD4`, `925L`, `G4YW`, `DZQV`), each fold excludes 1 donor and selects 24 marker genes from the remaining 3 donors across all 3 populations (naive CD8, naive CD4, NK), omitting `CD8A` and `CD8B`. Both 2-type and 3-type checks use those same 24-gene panels (the 2-type model omits the NK coefficient). Reference envelopes use `[max(0, min - k * max), min(10^6, (1 + k) * max)]` at padding levels k = 0, 0.10, and 0.25.
- **Synthetic 256-gene 6v6 count fixture (`count_demo.py`, `count_example/`):** Deterministic multinomial draw (1,000,000 reads/library; 6 control libraries at 8–12% `type_A`, mean 10%; 6 comparison libraries at 20–25% effective share, mean 22.5%; 66 shifted rows `SYN_MARK` + `SYN_001..SYN_065` and 190 flat rows `SYN_066..SYN_255`). Three opposing histories (`t = 1.25, 1.00, 0.75`) yield identical multinomial probabilities across all 256 genes and all 12 libraries. `count_example/latent_truth_DO_NOT_SUBMIT.tsv` records those local-only true parameters and must never be submitted to an API.

## Staged tabular inventory (programmatic dimensions)

| Path | Data rows | Columns | Bytes | Layer / Source |
|---|---:|---:|---:|---|
| `sources.csv` | 2 | 3 | 450 | Pinned upstream URLs and SHA-256 hashes |
| `pilot/signature.csv` | 1 | 3 | 54 | Pinned `TIL10` `CD8A` CD8 and non-Treg CD4 entries |
| `pilot/sprint_mixtures.csv` | 5 | 5 | 403 | Fixed-baseline `TIL10` mixture grid |
| `results/profiles.csv` | 4 | 12 | 926 | Primary 4-donor `GSE107011` mixtures (`study.py`) |
| `results/scale.csv` | 127 | 5 | 10,448 | Per-sample `ERCC-` removal and endogenous TPM sums (`study.py`) |
| `results/truth.csv` | 72 | 13 | 9,163 | 72-scenario software grid (`4 donors × 3 CD8 × 2 NK × 3 mult`, `study.py`) |
| `results/known_background.csv` | 360 | 7 | 23,924 | Known-background bounds across 5 error bands (`crosscheck.py`) |
| `results/panel.csv` | 96 | 4 | 3,208 | 4 folds × 24 non-target marker genes (`study.py`) |
| `results/intervals.csv` | 432 | 16 | 39,785 | 72 contrasts × 2 models × 3 padding levels (`study.py`) |
| `results/conflicts.csv` | 47 | 8 | 14,070 | Minimal non-target conflict records (`crosscheck.py`) |
| `results/points.csv` | 288 | 15 | 46,829 | 72 contrasts × 4 out-of-fold point estimators (`study.py`) |
| `results/pbmc_check.csv` | 13 | 7 | 1,241 | Unweighted `scipy.optimize.nnls` on 13 observed PBMCs (`study.py`) |
| `results/audit_bulk_summary.csv` | 5 | 13 | 1,823 | DESeq2 1.54.1 vs. local compiled `expression.audit.bulk` v1 summary (zero hosted jobs) |
| `results/audit_bulk_per_gene.csv` | 256 | 21 | 49,044 | All 256 per-gene rows comparing DESeq2 1.54.1 and local `expression.audit.bulk` v1 (no signature vs. signature at 0.05 and 0.00) |
| `new_checks/paired_change.csv` | 5 | 12 | 817 | Exploratory paired-change sensitivity bounds (`robustness.py` / `paired_change.py`) |
| `new_checks/reading_ranges.csv` | 4 | 4 | 240 | Exploratory share + bulk-reading uncertainty bounds (`robustness.py`) |
| `new_checks/panel_distance.csv` | 24 | 9 | 10,412 | Exploratory minimum marker exclusions on 24 panels (`check_reference.py`, verified by mixed-integer optimization) |
| `new_checks/compatible_control.csv` | 288 | 10 | 27,597 | Exploratory 3-donor training-mean positive control (`compatible_control.py`) |
| `new_checks/pbmc_context.csv` | 13 | 6 | 1,392 | Exploratory 13-PBMC equal-weight 28-type baseline vs. unweighted `nnls` (`robustness.py`) |
| `new_checks/pbmc_sensitivity.csv` | 65 | 5 | 4,903 | Exploratory row-scaled `scipy.optimize.nnls` across 5 weighting variants (`robustness.py`) |
| `new_checks/marker_exclusion.csv` | 3 | 8 | 479 | Exploratory practitioner least-squares check on synthetic counts (`robustness.py`) |
| `count_example/counts.tsv` | 256 | 13 | 17,456 | Synthetic 6v6 integer count matrix (`count_demo.py`) |
| `count_example/metadata.tsv` | 12 | 2 | 182 | Sample group assignments (`count_demo.py`) |
| `count_example/signature.tsv` | 256 | 3 | 4,118 | Declared two-type reference (`count_demo.py`) |
| `count_example/latent_truth_DO_NOT_SUBMIT.tsv` | 24 | 6 | 774 | Local-only verification table of true weights and 3 histories; never submit to an API |

Exact SHA-256 checksums for every companion file are recorded in `SHA256SUMS.txt` and `sha256_manifest.json`. See the companion analyses on [compositional normalization](https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/), [pseudobulk label double-dipping](https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/), and [paired donors](https://lixiviant.ai/analyses/airway-paired-donors/) for related expression workflows.
