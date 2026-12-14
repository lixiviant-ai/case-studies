# Agent Orientation: Bulk Tumor VAF + Copy-Number Ambiguity Study

- **Canonical analysis URL:** `https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/`
- **Primary Lixiviant workflows:** `variant.analyze_tumor_cna`, `variant.design_distinguishing_assay`, `phylo.cna.raw`
- **Quick check (stdlib only, <1 s):** `python3 verify_bulk_vaf_alias.py` (verifies 3 shared-trunk opposing pairs across 72 bulk channels)
- **Public datasets (fetch via `fetch_public_data.sh`):**
  1. HGSOC multi-region benchmark (`p2`, `p3`, `p9`): Zenodo `15065504`, `CC BY 4.0`
  2. Longitudinal pediatric B-ALL cohort (14 patients): `morrislab/orchard` `data/BALL.zip`, `MIT`
- **Sanitized result tables:** `summary_tables/hgsoc_tool_concordance.csv`, `summary_tables/pyclone_vi_summary.csv`, `summary_tables/ball_longitudinal_ties.csv`, `summary_tables/lixiviant_audit_summary.csv`, `summary_tables/alias_scenarios.csv`
- **Scope note:** Bulk mixing equivalence is evaluated on idealized population averages matched strictly inside the 95% binomial confidence intervals of the observed sequencing counts; structural non-identifiability present at exact population averages persists even at infinite bulk sequencing depth before finite-read noise is added.
