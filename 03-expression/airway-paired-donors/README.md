# Paired Airway Donor RNA-seq Audit (`GSE52778`, 4 Paired Donors, 16,139 Genes)

Companion verification repository for the Lixiviant analysis:
**[https://lixiviant.ai/analyses/airway-paired-donors/](https://lixiviant.ai/analyses/airway-paired-donors/)**

## Question Answered

In a four-donor paired bulk RNA-seq study (**Himes et al., *PLOS ONE* 2014, `GSE52778`**, via Bioconductor `airway`), `DESeq2` (`1.54.1`), `PyDESeq2` (`0.7.0`), and Lixiviant's paired negative-binomial model (`expression.complete.bulk` v3) all place exploratory spotlight gene **`GREM1` (`ENSG00000166923`, `log₂FC = −0.51`)** on the 1% Benjamini–Hochberg (BH) shortlist after dexamethasone treatment. This companion package verifies whether that 1% call—and the broader 16,139-gene shortlist—holds across four count-model families, exposure-scale sensitivity, paired open-source leave-one-donor-out (LODO) refits, and exact paired donor sign-flip randomization.

## Headline Results (`GSE52778`, 4 Paired Donors, 16,139 Expressed Genes)

| Method / Layer | 1% BH Calls (of 16,139) | 5% BH Calls (of 16,139) | `GREM1` (`ENSG00000166923`) | Positive Control `CRISPLD2` (`ENSG00000103196`) |
| :--- | ---: | ---: | :--- | :--- |
| `DESeq2` 1.54.1 Wald (matched / default) | 2,934 / 2,934 | 4,068 / 4,081\* | `0.00965` (passes 1%) | `1.63 × 10⁻⁴⁵` (passes 1%) |
| `DESeq2` 1.54.1 LRT (matched) | 2,917 | 4,049 | `0.01091` (fails 1%) | `8.74 × 10⁻⁴⁰` (passes 1%) |
| `PyDESeq2` 0.7.0 (matched / default) | 2,802 / 2,808 | 3,878 / 3,878 | `0.00249` / `0.00245` (passes 1%) | `1.48 × 10⁻⁶⁰` (passes 1%) |
| `edgeR` 5.0.0 QL-F (default / `robust=TRUE`) | 2,686 / 2,658 | 4,985 / 4,957 | `0.04767` / `0.05102` (fails 1%) | `5.43 × 10⁻⁵` (passes 1%) |
| `limma-voom` 4.0.0 (default) | 2,822 | 5,056 | `0.02842` (fails 1%) | `1.52 × 10⁻⁵` (passes 1%) |
| R 4-model consensus (`DESeq2` Wald/LRT, `edgeR`, `voom`) | 2,530 | 4,000 | Fails 1% (passes 5%) | Passes 1% & 5% |
| Lixiviant `expression.complete.bulk` (v3) | 2,792 | 3,863 | `0.00261` (passes 1%) | `3.26 × 10⁻⁶⁰` (passes 1%) |
| Lixiviant `expression.audit.bulk` (v1, 4/4 / locked in) | 2,693 / 2,480 | 4,770 / 3,005 | 2/4 models at 1%; scale-sensitive (`0.187 ≤ 0.20`) | 4/4 models & locked in (`2.273 > 0.20`) |
| Lixiviant `expression.donor.inference` (v2, `2⁴ = 16`) | 0 | 0 | `p = 4/16 = 0.250` (BH `0.401`) | `p = 2/16 = 0.125` (BH `0.261`) |

*\*Default `DESeq2` independent filtering retains 16,139 finite genes at 1% BH and 15,826 at 5% BH; default `PyDESeq2` retains 15,826 finite genes at 1% BH and 16,139 at 5% BH. Matched-family runs disable `independentFiltering` and `cooksCutoff` (`independent_filter` / `cooks_filter` in `PyDESeq2`) so every engine tests the identical 16,139-gene universe.*

Key verified findings and scope limits:
- **Exploratory spotlight (`GREM1`):** `GREM1` was selected exploratorily (not pre-declared). Normalized expression falls in three donor lines (`N052611` −0.587, `N061011` −0.845, `N61311` −0.775) and rises in `N080611` (+0.194).
- **Paired open-source LODO fragility (separate from `expression.audit.bulk` on `n = 4`):** On four donors, `expression.audit.bulk` returns zero donor-deletion flags (`lodo_fragile_count = 0`); donor-deletion fragility comes strictly from paired open-source LODO refits across all four engines (`1,462 / 2,934 = 49.8%` in `DESeq2` at 1% BH and `2,012 / 4,068 = 49.5%` at 5% BH; `45.7%` in `PyDESeq2`, `58.6%` in `edgeR-QL`, `52.9%` in `limma-voom`). Among `DESeq2` 1% calls not locked in by `expression.audit.bulk`, **547 of 554 (98.7%)** fail paired open-source `DESeq2` LODO (and 1,174 of 1,190, **98.7%**, at 5%). Dropping any of the three downward donors pushes `GREM1` to `DESeq2` `padj = 0.074–0.129` (while dropping discordant `N080611` gives `1.30 × 10⁻¹²`).
- **Distribution-free floor on four donor pairs:** Four paired donors admit only `2⁴ = 16` sign assignments, fixing the minimum two-sided randomization p-value at `p_min = 2/16 = 0.125` and proving **`0 / 16,139`** distribution-free 5% (or 1%) BH calls in `expression.donor.inference`. Four donor pairs alone cannot calibrate true FDR.
- **Controls pass cleanly:** Pre-declared positive control `CRISPLD2` clears all 4 models, stays locked in, and remains `≤ 1.23 × 10⁻³` across all 16 paired open-source LODO refits (`4 donors × 4 engines`). Negative controls `SCYL3` and `GAPDH` pass `0 / 4` models, and all `3 / 3` balanced 2-vs-2 donor null swaps return **`0 / 16,139`** calls across every model at 1% and 5%.

## Quick Independent Verification (`<1s`, Python Standard Library Only)

No R installation, Bioconductor packages, third-party Python libraries, or Lixiviant API key are required:

```bash
python verify_airway_paired_donors.py
```

`verify_airway_paired_donors.py` checks all `13 / 13` SHA-256 digests in `sha256_manifest.json`, recomputes within-donor normalized `log₂` ratios directly from raw spotlight counts and `DESeq2` size factors, enumerates the exact `2⁴ = 16` sign-flip test and analytical paired-t LODO p-values, recomputes Benjamini–Hochberg step-up adjusted p-values from scratch across all 16,139 genes for seven paired models, and verifies every summary count, scale-horizon margin (`|log₂FC| − 1.96·SE > 0.20`), positive/negative control, and balanced null swap.

## Full Baseline Reproduction (`R 4.6.2` & `Python 3.13`)

Full raw GEO count matrices are reconstructed locally from Bioconductor `airway` rather than redistributed in this repository:

```bash
# 1. Reconstruct counts.tsv + metadata.tsv from Bioconductor airway and run R baselines, LODO, and null swaps
Rscript baseline/run_airway_baselines.R out

# 2. Run PyDESeq2 0.7.0 (default, matched-family, and paired LODO)
python baseline/run_pydeseq2_baseline.py out/counts.tsv out/metadata.tsv out

# 3. Re-render publication figures (requires matplotlib and lixfig on PYTHONPATH or LIXFIG_DIR)
python figures/render_figures.py
```

## Repository Contents

- `verify_airway_paired_donors.py` — Standalone standard-library Python verifier (`<1s`, zero Lixiviant dependency).
- `sha256_manifest.json` — SHA-256 integrity manifest covering all 13 companion data/baseline/request files, reconstructed input digests, and 8 verified NCBI GEO sample accessions.
- `baseline/run_airway_baselines.R` — Reconstructs `counts.tsv`/`metadata.tsv` from Bioconductor `airway` and runs `DESeq2` (Wald & LRT, default & matched), `edgeR` (QL-F default & robust), `limma-voom`, 4-donor LODO, and 3 balanced null swaps.
- `baseline/run_pydeseq2_baseline.py` — Runs `PyDESeq2` 0.7.0 (default, matched-family, and 4-donor LODO).
- `results/headline_summary.csv` — Cohort-wide 1% and 5% BH call counts, cross-model overlaps, and open-source LODO totals.
- `results/spotlight_genes.csv` — Complete per-model, audit, randomization, and LODO metrics for `GREM1`, `CRISPLD2`, `SCYL3`, and `GAPDH`.
- `results/grem1_donors.csv` & `results/control_genes_donors.csv` — Per-donor raw reads and normalized `log₂` ratios for spotlight and control genes.
- `results/sample_metadata_and_size_factors.csv` — Verified GEO/SRA accessions (`GSM1275862–GSM1275875`, `SRR1039508–SRR1039521`) and `DESeq2` size factors.
- `results/null_swaps_summary.csv` — Exhaustive balanced 2-vs-2 donor null-swap counts (`0 / 16,139` across all models).
- `results/paired_model_comparison_16139.csv.gz` — Full 16,139-gene sanitized comparison table across all baselines and live Lixiviant workflows.
- `lixiviant_request_*.json` — Documented API request templates for `expression.intake`, `expression.complete.bulk`, `expression.audit.bulk`, and `expression.donor.inference`.
- `figures/` — Published hero 2-panel plate (`airway-decisions.{png,svg,json}`), donor lollipop plot (`airway-donors.png`), LODO micro-visual (`airway-fragility-square.{png,svg,json}`), and `render_figures.py`.
- `DATA_PROVENANCE.md`, `AGENTS.md`, `SKILL.md` — Provenance ledger and machine-readable agent workflow guidance.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/airway-paired-donors/
- **Lixiviant Workflows:**
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
- **Upstream Baseline Tools:** `DESeq2` v1.54.1 (`https://bioconductor.org/packages/release/bioc/html/DESeq2.html`), `PyDESeq2` v0.7.0 (`https://pypi.org/project/pydeseq2/`), `edgeR` v5.0.0 (`https://bioconductor.org/packages/release/bioc/html/edgeR.html`), `limma` v4.0.0 (`https://bioconductor.org/packages/release/bioc/html/limma.html`)
- **Primary Dataset & License:** Himes et al. (*PLOS ONE*, 2014), `GSE52778` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778`, Bioconductor `airway` `https://bioconductor.org/packages/release/data/experiment/html/airway.html`, DOI `https://doi.org/10.1371/journal.pone.0099625`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / LGPL `https://www.gnu.org/licenses/lgpl-3.0.en.html`)
