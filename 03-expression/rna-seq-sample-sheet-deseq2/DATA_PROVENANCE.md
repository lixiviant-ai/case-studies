# Data Provenance, Row Counts, and Verification Scope (`rna-seq-sample-sheet-deseq2`)

This file documents the upstream sources, licenses, exact programmatic data-row counts, baseline environments, and local `expression.intake` execution boundaries for the RNA-seq sample-sheet audit study.

## Upstream Data Sources and Packaging Policy

1. **Brooks et al. (2011) / `bioc/pasilla` v1.43.0 (LGPL):**
   - Primary publication: Angela N. Brooks et al. (2011), *Conservation of an RNA regulatory map between Drosophila and mammals*, *Genome Research* 21(2):193-202, DOI https://doi.org/10.1101/gr.108662.110 (the seven-library pasilla example from GEO GSE18508; PMID 20921232).
   - Bioconductor data package: Wolfgang Huber and Alejandro Reyes, `bioc/pasilla` v1.43.0, pinned commit `87f44574a7dfebb18c02655bb60571bf7334edba` (https://github.com/bioc/pasilla/tree/87f44574a7dfebb18c02655bb60571bf7334edba; LGPL https://www.gnu.org/licenses/lgpl-3.0.html).
   - Packaging policy: We fetch the pinned source files on demand and verify their hashes (`raw/pasilla_gene_counts.tsv`, SHA-256 `ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad`; `raw/pasilla_sample_annotation.csv`, SHA-256 `1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745`) via `python -B fetch_pasilla.py --replay`, which also rebuilds derived count copies (`examples/neutral_counts.tsv`, `examples/confounded_counts.tsv`). Full source attribution and LGPL notice apply to both upstream files and to derived extracts such as the seven-library `FBgn0000071` table (`results/focal.csv`) and summary ledgers.
2. **Yu et al. (2023) Quartet Reference-Material Layouts (CC BY 4.0, design allocations only):**
   - Primary publication: Ying Yu et al. (2023), *Correcting batch effects in large-scale multiomics studies using a reference-material-based ratio method*, *Genome Biology* 24(1):201, DOI https://doi.org/10.1186/s13059-023-03047-z (CC BY 4.0 https://creativecommons.org/licenses/by/4.0/).
   - Zero Quartet RNA-seq count values are used or redistributed. The 9 hypothetical design layouts (`balanced.csv`, `split.csv`, `add_1.csv`, `add_2.csv`, `add_3.csv`, `with_reference.csv`, `new_abc.csv`, `new_double.csv`, `two_new.csv`) model 45 to 90 reference-material repeats (`D5`, `D6`, `F7`, `M8`, not independent biological donors) strictly for additive contrast estimability cuts.
3. **Lixiviant Scripts, Documentation, and Dark-Plate Figures (MIT License):**
   - Licensed under the [MIT License](https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE). Complete file checksums are recorded in `SHA256SUMS.txt` and `sha256_manifest.json`.

## Programmatic Row Counts of Shipped Tables

Every data-row count below was computed programmatically via Python `csv.reader` (excluding the single header row for `.csv` and `.tsv` files; counting total lines for `.txt`):

| File | Programmatic Row Count | Structure & Role |
| :--- | ---: | :--- |
| `examples/pasilla_counts_header.tsv` | 0 data rows | 1-line header (`gene_id` + 7 `pasilla` library IDs) for offline `check_sheet.py` and `reorder_sheet.py` demos |
| `examples/neutral_counts_header.tsv` | 0 data rows | 1-line header (`gene_id` + 7 neutral IDs `L05..L04`) for offline demos |
| `examples/keyed.tsv`, `reordered.tsv`, `false_positional.tsv`, `duplicate.tsv`, `one_exchange.tsv`, `neutral_keyed.tsv`, `neutral_one_exchange.tsv` | 7 data rows each | 3 columns (`sample_id`, `batch`, `condition`); `pasilla` and neutral-ID sample sheets (`neutral_keyed.tsv` is the simulated answer key) |
| `examples/missing.tsv` | 6 data rows | Missing-sample control (`treated3` omitted) |
| `examples/confounded.tsv` | 4 data rows | Confounded subset after dropping `{treated1, untreated3, untreated4}` |
| `examples/balanced.csv`, `split.csv` | 45 data rows each | 15-batch Quartet-inspired reference-repeat layouts (`D5`, `F7`, `M8`) |
| `examples/add_1.csv`, `add_2.csv`, `add_3.csv` | 46, 47, 48 data rows | Hypothetical 1-, 2-, and 3-bridge additions onto `split.csv` |
| `examples/with_reference.csv` | 90 data rows | `split.csv` plus `D6` reference material in every batch (loses `D5` vs. `M8` on dropping the 5 `D5` or 5 `M8` batches) |
| `examples/new_abc.csv`, `new_double.csv`, `two_new.csv` | 48, 51, 51 data rows | Closed-batch additions onto `split.csv` (1 or 2 new batches `N1`, `N2`) |
| `results/crosswalk.csv` | 7 data rows | Keyed vs. positional condition and read-layout mapping across the 7 `pasilla` columns |
| `results/neutral_crosswalk.csv` | 7 data rows | Original `pasilla` ID to neutral `L01..L07` mapping |
| `results/directions.csv` | 14,599 data rows | Per-gene descriptive mean-CPM directions and 2-fold flags (SHA-256 `5ccbfe88831f5cfca831aba2b3dbb4fb2d7743a4d920d0b78d5d2b48c858df01`) |
| `results/sensitivity.csv` | 4 data rows | Positional reversal counts across 4 count filters (at least 1, 3, 4, or 7 libraries) |
| `results/focal.csv` | 7 data rows | Per-library counts, full depths, and CPM for exploratory focal gene `FBgn0000071` |
| `results/focal_means.csv` | 2 data rows | Treated/untreated mean CPM and ratio for `FBgn0000071` (`keyed` vs. `false_positional`) |
| `results/fixed_layout.csv` | 18 data rows | All 18 fixed-layout allocations (1 keyed, 6 single, 9 double, 2 six-label), reversals, strong reversals, and focal ratios |
| `results/single_exchange_by_gene.csv` | 8,148 data rows | Per-gene count of reversals and strong reversals across the 6 same-layout single swaps |
| `results/label_checks.csv` | 2 data rows | Both minimum size-3 confirmation sets under fixed margins |
| `results/design.csv` | 29 data rows | 11 layouts (9 Quartet-inspired / 27 rows + 2 `pasilla` / 2 rows): rank, estimability, row/batch cuts |
| `results/r_constructor.tsv` | 3 data rows | R 4.6.2 / DESeq2 1.54.1 constructor probes (`out_of_order`, `keyed`, `false_positional`) |
| `results/r_rank.tsv` | 2 data rows | R `model.matrix(~ type + condition)` ranks (3/3 for `keyed` and `false_positional`) |
| `results/r_sessionInfo.txt` | 44 lines | Full R 4.6.2 / DESeq2 1.54.1 / SummarizedExperiment 1.44.0 session record |
| `results/expression_intake_summary.csv` | 8 data rows | Local `expression.intake` v1 outcomes across 8 `pasilla` controls (5 completed clean, 1 blocking design finding, 2 stopped at inspection) |
| `shortlist_results/shortlist.csv` | 2 data rows | Mutually exclusive 284-gene (`ordinary_means`) and 293-gene (`fixed_layout_mix`) shortlist fate counts across all 6 single swaps |
| `shortlist_results/scenarios.csv` | 38 data rows | All 19 scenarios per metric (`keyed`, `single_1..6`, `other_7..17`, `positional`): all-8,148 reversals and fixed-shortlist partition |
| `shortlist_results/membership.csv` | 577 data rows | Per-gene shortlist membership and below-2x scenario index (284 ordinary + 293 common mix) |
| `shortlist_results/focal.csv` | 38 data rows | Exact fraction and displayed treated/untreated ratios for `FBgn0000071` across all 19 scenarios per metric |
| `shortlist_results/confirmations.csv` | 21 data rows | Minimum agreeing confirmation sets for direction, twofold threshold, and complete assignment per metric |
| `shortlist_results/filters.csv` | 8 data rows | Positional sensitivity across 4 count filters (`k` = 1, 3, 4, 7) for both metrics |
| `shortlist_results/matrix_qc.csv` | 2 data rows | Matrix dimensions, all-zero rows, and constant rows (`full` 102,193 cells / 2,240 constant; `confounded` 58,396 cells / 2,697 all-zero / 2,712 constant) |

## Verification Layers, Baseline Pins, and Local `expression.intake` Scope

- **Offline demo and consistency layer (Python 3.10+ stdlib):** `check_sheet.py`, `reorder_sheet.py`, `design_check.py`, `verify.py --manifest` (checks SHA-256 hashes, bundled tables, 128 subsets, and 1,595 evaluative rank calls; hash checks alone verify file integrity without rederiving counts from absent source files), `test_controls.py` (8 tests), and `test_reorder.py` (5 tests).
- **Source reconstruction layer (after `fetch_pasilla.py --replay`):** `check_sample_sheet_claims.py`, `verify_shortlist.py` (independent fraction recomputation plus positional identity), `check_bounds.py` (16/3 and 15/2 inequalities, equality vectors, 1.5x/2x/3x sweep, 18 newcomers, and 1.011/1.006/1.021 counterweight ratios), and `verify.py --require-raw`.
- **R Baseline (`baseline.R`):** Executed on R 4.6.2 with DESeq2 1.54.1 and SummarizedExperiment 1.44.0 (`results/r_sessionInfo.txt`), stopped at `DESeqDataSetFromMatrix()` under `~ type + condition` with raw integer counts and zero model fitting.
- **Python Baseline (`baseline_pandas.py`):** Published `requirements.txt` pins **non-yanked `pandas==2.2.3`, `numpy==2.3.5`, and `matplotlib==3.10.8`** (Python 3.11+, verified in a clean Python 3.13.5 environment matching all 14,599/14,599 rows of `results/directions.csv`, scramble recovery, and 3 invalid-join stops). Historical run record: an earlier run also matched all 14,599/14,599 rows on `pandas 2.3.3` and `NumPy 2.4.0` (subsequently marked yanked on PyPI and replaced in `requirements.txt`).
- **Local `expression.intake` v1 Controls (`results/expression_intake_summary.csv`):** Executed locally across 8 control cases with zero hosted API jobs and zero credits spent (`type` mapped to `batch`, `allow_fractional_counts: false` overriding the default `true`, `sex_column` omitted because human-symbol markers do not apply to *Drosophila* `FBgn` IDs): **5 cleanly completed controls, 1 completed with a blocking design finding (`confounded`), and 2 stopped at inspection (`duplicate`, `missing`, reconciliation not applicable)**. The companion scripts calculated the printed numeric ranks (3/3 vs. 2/3), shortlist ledgers, and Quartet cuts; `design_check.py` reports minimum row loss and individually critical batches, while `replay.py` computes arbitrary multi-batch cuts.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/rna-seq-sample-sheet-deseq2/
- **Lixiviant Workflows:**
  - `expression.intake` (1 credit): https://lixiviant.ai/docs/modules/expression/intake/
- **Platform Guides & Related Analyses:** Workflows (https://lixiviant.ai/workflows), Inputs (https://lixiviant.ai/docs/inputs/), Quotes (https://lixiviant.ai/docs/quotes/), Results (https://lixiviant.ai/docs/results/), MCP (https://lixiviant.ai/docs/mcp/), Airway Paired Donors (https://lixiviant.ai/analyses/airway-paired-donors/), Paired-Donor BH Fragility (https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/), MC38 Tumor Origins (https://lixiviant.ai/analyses/mc38-tumor-origins/)
- **Upstream Baseline Tools & Methods:**
  - DESeq2 1.54.1 & Vignette (R 4.6.2, SummarizedExperiment 1.44.0): https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#count-matrix-input (Love et al. 2014, DOI https://doi.org/10.1186/s13059-014-0550-8)
  - pandas 2.2.3 (`pandas.merge`): https://pandas.pydata.org/docs/reference/api/pandas.merge.html and NumPy 2.3.5 (https://numpy.org/)
- **Primary Datasets & Licenses:**
  - Brooks et al. (2011), seven-library pasilla example from GEO GSE18508 (DOI https://doi.org/10.1101/gr.108662.110, PMID 20921232) via Huber & Reyes `bioc/pasilla` v1.43.0 (https://github.com/bioc/pasilla/tree/87f44574a7dfebb18c02655bb60571bf7334edba, LGPL https://www.gnu.org/licenses/lgpl-3.0.html)
  - Yu et al. (2023), Quartet reference-material design allocations (DOI https://doi.org/10.1186/s13059-023-03047-z, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/)
