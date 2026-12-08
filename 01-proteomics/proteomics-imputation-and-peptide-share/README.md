# Label-Free Proteomics: Imputation Seed Stability & Shared-Peptide Share Audit

Companion scripts, sanitized summary tables, and public API request templates for:

**[The double mirage in label-free proteomics: seed-dependent imputation hits and razor-peptide shares that breach bounded-response limits](https://lixiviant.ai/analyses/proteomics-imputation-and-peptide-share/)**

## Quick 10-Second Verification (Zero Dependencies)

Verify the shared-peptide protein-share bounds for the human paralog pair STAT5A/STAT5B (25× response spread) and the cross-species ortholog chimera CSK21 yeast/human (9× and 25× response spreads) directly from verbatim HYE124 Sample A1 peptide intensities using Python's standard library alone:

```bash
python verify_peptide_share.py
```

Expected runtime: under 0.05 seconds. The script constructs explicit non-negative abundance and peptide-response witnesses reproducing every measured peptide intensity to `< 10⁻¹⁵` relative error and proves why MaxQuant's razor attributions (89.50% STAT5A / 10.50% STAT5B; 3.80% CSK21 yeast) lie strictly outside the feasible share intervals.

## Full 100-Seed Imputation & Reactome Pathway Audit

To reproduce the complete 100-seed Perseus, MinDet, and complete-case benchmark on HYE124 (PXD028735 / Zenodo 24418695) and Föll et al. (2018) (Zenodo 17177151) alongside downstream Reactome over-representation analysis:

```bash
pip install numpy scipy
# Download the three open public files listed in DATA_PROVENANCE.md into ./public_data/
python run_proteomics_imputation_baseline.py --data-dir ./public_data --out-dir ./results_sanitized
```

## Repository Contents

- `verify_peptide_share.py` — Zero-dependency witness verifier for STAT5A/STAT5B and CSK21 shared-peptide share intervals (< 0.05 s).
- `run_proteomics_imputation_baseline.py` — Reproducible 100-seed Perseus, MinDet, and complete-case benchmark under exact Smyth (2004) `limma` moderated *t*-tests, Welch *t*-tests, and Reactome ORA.
- `DATA_PROVENANCE.md` — Exact public dataset accessions, licenses, DOIs, and download instructions.
- `results_sanitized/`
  - `imputation_100seeds_summary.csv` — Cohort-level benchmark metrics across HYE124 and Föll et al. (2018).
  - `hye124_false_positive_humans.csv` — All 90 unchanged 1:1 human background proteins falsely flagged in at least one Perseus seed or under MinDet.
  - `pathway_seed_flips_summary.csv` — All 7 Reactome pathways reaching BH ≤ 0.05 across 100 Perseus seeds on Föll et al. (2018) vs. the 167-gene seed-invariant core.
  - `peptide_group_share_summary.csv` — All 66 verified shared-peptide share audits across 11 targets, Samples A1 and B1, and response spreads 9×, 25×, and 100×.
- `requests/` — Sanitized public Lixiviant API request templates for `proteomics.raw-protein-table.v2`, `proteomics.audit-quantification.v1`, and `functional.ora_batch.launch_v2`.

## Lixiviant Workflows & Documentation

- [Quickstart Guide](https://lixiviant.ai/docs/quickstart/)
- [Proteomics Module Overview](https://lixiviant.ai/docs/modules/proteomics/)
- [`proteomics.raw-protein-table.v2`](https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/) — Checked vendor intake without imputing missing cells (1 credit).
- [`proteomics.audit-quantification.v1`](https://lixiviant.ai/docs/modules/proteomics/audit-quantification/) — Shared-peptide feasible share intervals across connected protein components (1 credit per target).
- [`proteomics.mnar-sign-test.v1`](https://lixiviant.ai/docs/modules/proteomics/mnar-sign-test/) — Imputation-free directional sign certification under a common monotone detector (5 credits).
- [`functional.ora_batch.launch_v2`](https://lixiviant.ai/docs/modules/functional/ora-batch/) — Deterministic downstream pathway over-representation analysis (1 credit).
