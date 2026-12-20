---
name: airway-paired-donor-bulk-audit
description: Audit small-cohort paired bulk RNA-seq differential expression shortlists (DESeq2, PyDESeq2, edgeR, limma-voom) for cross-model disagreement, exposure-scale sensitivity, single-donor deletion fragility, and finite-sample donor randomization floors.
---

# Paired Small-Cohort Bulk RNA-seq Audit Checklist

Use this skill whenever a paired bulk RNA-seq experiment with a small donor count (`n = 3` to `8` paired donors) produces candidate genes near a 1% or 5% Benjamini–Hochberg (BH) cutoff in `DESeq2` or `PyDESeq2`.

## Step-by-Step Procedure

1. **Validate matrix alignment and design hygiene (`expression.intake`):**
   Check raw counts and sample metadata for identifier mangling, sample swaps, depth outliers, and batch-condition confounding before differential testing (`https://lixiviant.ai/docs/modules/expression/intake/`).
2. **Match the tested gene universe and disclose upstream defaults:**
   Record exact software versions (`DESeq2`, `PyDESeq2`, `edgeR`, `limma`) and report both upstream default filtering (`independentFiltering=TRUE, cooksCutoff=TRUE`) and matched-universe (`FALSE`) denominators side by side.
3. **Fit paired bulk differential expression and inspect donor-level signs (`expression.complete.bulk`):**
   Fit the paired model (`~ donor_id + condition`) and inspect per-donor normalized `log₂` ratios (`https://lixiviant.ai/docs/modules/expression/complete-bulk/`). Flag any candidate gene where one or more donors move opposite to the reported fold change (as `N080611` at `+0.194` does for `GREM1` in `GSE52778`).
4. **Audit cross-model invariance and exposure-scale sensitivity (`expression.audit.bulk`):**
   Upload raw counts, paired metadata, and your reported `DESeq2`/`PyDESeq2` table to `expression.audit.bulk` (`https://lixiviant.ai/docs/modules/expression/audit-bulk/`) to separate genes clearing all four model families (NB Wald, NB LRT, QL-F, Voom-EB) and the declared `±0.20 log₂` exposure-scale horizon from model-sensitive or scale-sensitive calls. Note that on `n = 4` donors, built-in LODO flagging reports `0` fragile genes (`lodo_fragile_count = 0`), so run explicit paired open-source LODO refits (`baseline/run_airway_baselines.R` and `baseline/run_pydeseq2_baseline.py`) to quantify single-donor deletion sensitivity.
5. **Check the finite-sample donor randomization ceiling (`expression.donor.inference`):**
   Run `expression.donor.inference` (`https://lixiviant.ai/docs/modules/expression/donor-inference/`) to determine whether the cohort size supports distribution-free FDR control at your target cutoff (for `d = 4` pairs, `2⁴ = 16` gives `p_min = 0.125`, yielding `0` distribution-free BH calls at 5% or 1%).
6. **Verify controls:**
   Confirm at least one pre-declared positive control (e.g., `CRISPLD2` in `GSE52778`), negative control genes (`SCYL3`, `GAPDH`), and balanced null label swaps (`0` calls across models).

## Reference Verification Script

Run `python verify_airway_paired_donors.py` inside `03-expression/airway-paired-donors` (`<1s`, Python standard library only) to verify all `13 / 13` SHA-256 digests and every baseline, cross-model, LODO, control, and randomization figure on `GSE52778`.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/airway-paired-donors/
- **Lixiviant Workflows:**
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
- **Upstream Baseline Tools:** `DESeq2` v1.54.1 (`https://bioconductor.org/packages/release/bioc/html/DESeq2.html`), `PyDESeq2` v0.7.0 (`https://pypi.org/project/pydeseq2/`), `edgeR` v5.0.0 (`https://bioconductor.org/packages/release/bioc/html/edgeR.html`), `limma` v4.0.0 (`https://bioconductor.org/packages/release/bioc/html/limma.html`)
- **Primary Dataset & License:** Himes et al. (*PLOS ONE*, 2014), `GSE52778` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778`, Bioconductor `airway` `https://bioconductor.org/packages/release/data/experiment/html/airway.html`, DOI `https://doi.org/10.1371/journal.pone.0099625`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / LGPL `https://www.gnu.org/licenses/lgpl-3.0.en.html`)
