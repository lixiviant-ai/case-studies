# Agent Guidance: Auditing Small-Cohort Paired Bulk RNA-seq Shortlists

This folder documents and verifies cross-model disagreement, exposure-scale sensitivity, paired leave-one-donor-out (LODO) fragility, and finite-sample randomization floors on Himes et al. (2014) paired human airway smooth muscle RNA-seq (`GSE52778`, 4 paired donors, 16,139 expressed genes). Autonomous bioinformatics agents should apply these rules whenever interpreting small-cohort paired differential expression calls.

## Practical Rules for Agents Running Paired Bulk RNA-seq

1. **Never treat single-engine `DESeq2` or `PyDESeq2` agreement as cross-family invariance.**
   Both tools fit negative-binomial Wald models. On `GSE52778`, `GREM1` (`ENSG00000166923`, exploratory spotlight) passes 1% BH in `DESeq2` Wald (`0.00965`), `PyDESeq2` (`0.00249`), and `expression.complete.bulk` (`0.00261`), yet fails 1% BH in `DESeq2` LRT (`0.01091`), `limma-voom` (`0.02842`), and `edgeR` QL-F (`0.04767`; `0.05102` robust), and fails the `±0.20 log₂` exposure-scale horizon (`|log₂FC| − 1.96·SE = 0.1865 ≤ 0.20`).
2. **Check matched-family versus default filtering explicitly.**
   Always report whether `DESeq2` (`independentFiltering`, `cooksCutoff`) or `PyDESeq2` (`independent_filter`, `cooks_filter`) used upstream defaults or matched-universe flags (`FALSE`), and report the finite tested gene denominator alongside shortlist totals (e.g., `16,139` vs. `15,826` finite genes).
3. **Separate cross-model/scale auditing from paired LODO deletion on `n = 4` cohorts.**
   On `n = 4` paired donors, `expression.audit.bulk` returns `0` built-in LODO flags (`lodo_fragile_count = 0`); agents must run explicit paired open-source LODO refits when donor count is this small. On `GSE52778`, `49.8%` of `DESeq2` 1% calls (`1,462 / 2,934`) fail paired open-source LODO—including `98.7%` (`547 / 554`) of the `DESeq2` calls that `expression.audit.bulk` declines to lock in—and `GREM1` collapses to `0.074–0.129` whenever any agreeing donor is omitted.
4. **Recognize the exact `2^d` donor randomization floor.**
   With `d = 4` paired donors, only `2⁴ = 16` sign assignments exist, fixing the minimum two-sided randomization p-value at `2/16 = 0.125`. No gene out of 16,139 (`0 / 16,139`) can reach distribution-free 5% or 1% BH significance—even pre-declared positive control `CRISPLD2` (`p = 2/16 = 0.125`, BH `0.261`). Any 1% or 5% shortlist on four pairs relies strictly on parametric count-model assumptions.

## Local Verification & Public Lixiviant Workflows

- **Zero-dependency local check:** Run `python verify_airway_paired_donors.py` (`<1s`, Python standard library only).
- **Public Lixiviant Expression workflows (deterministic upfront quote, billed only for completed verified runs):**
  - `expression.intake` — Validate raw count alignment, identifier hygiene, sample swaps, and design rank before fitting (`https://lixiviant.ai/docs/modules/expression/intake/`).
  - `expression.complete.bulk` — Fit paired multi-covariate bulk differential expression with model-based BH and exact donor sign-flip p-values (`https://lixiviant.ai/docs/modules/expression/complete-bulk/`).
  - `expression.audit.bulk` — Audit raw counts, metadata, and optional reported `DESeq2`/`PyDESeq2`/`edgeR` tables across four model families (NB Wald, NB LRT, QL-F, Voom-EB) and exposure-scale sensitivity (`https://lixiviant.ai/docs/modules/expression/audit-bulk/`).
  - `expression.donor.inference` — Run distribution-free paired donor randomization inference and verify whether cohort size can support the requested FDR level (`https://lixiviant.ai/docs/modules/expression/donor-inference/`).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/airway-paired-donors/
- **Lixiviant Workflows:**
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
- **Upstream Baseline Tools:** `DESeq2` v1.54.1 (`https://bioconductor.org/packages/release/bioc/html/DESeq2.html`), `PyDESeq2` v0.7.0 (`https://pypi.org/project/pydeseq2/`), `edgeR` v5.0.0 (`https://bioconductor.org/packages/release/bioc/html/edgeR.html`), `limma` v4.0.0 (`https://bioconductor.org/packages/release/bioc/html/limma.html`)
- **Primary Dataset & License:** Himes et al. (*PLOS ONE*, 2014), `GSE52778` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778`, Bioconductor `airway` `https://bioconductor.org/packages/release/data/experiment/html/airway.html`, DOI `https://doi.org/10.1371/journal.pone.0099625`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / LGPL `https://www.gnu.org/licenses/lgpl-3.0.en.html`)
