# KP-Tracer CRISPR Lineage Clade Ambiguity — Companion Data & Verification Kit

Companion repository for **[Same KP-Tracer CRISPR Barcodes, Two Equally Valid Tumor Trees](https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/)**.

## Quick Verification (< 0.2 s, Python 3 stdlib only)

```bash
python verify_clade_tie.py
```

`verify_clade_tie.py` independently verifies five classes of public results directly from plain Newick trees and derived KP-Tracer barcode matrices from Yang et al. (*Cell* 2022; [GSE191015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015), [Zenodo 5847462](https://zenodo.org/records/5847462), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)):

1. **`3457_Apc_T4_Fam` — Metastatic Clade `M15` (228 / 430 = 53.0% complete cells; 15 profiles / 217 cells across primary `T4` and metastases `L1` and `L2`):** Strictly binary `Tree A` (keeping `M15` monophyletic, matching `Startle v1.1.0`, `Cassiopeia 3.0.0`/`2.1.0` greedy, and Yang et al.'s published tree) and strictly binary `Tree B` (pulling the dominant 190-cell shared primary/metastasis profile `L36.AAAGCAATCACAACGT-1` out of `M15` and pairing it with primary-only `L36.CCACGGAGTTAAGAAC-1`) both satisfy `<= 2` origins per scar state, tie at the **exact global minimum unweighted parsimony score 29** (23 single-gain + 3 double-gain scars), and tie at **59.0861** under Yang et al.'s published empirical priors (`r5 = 2` and `r7 = 2` share identical empirical prior `0.6430834`).
2. **`3732_Lkb1_T1` — Clade `C4` (23 / 3,404 complete cells; 4 profiles / 8 cells):** Strictly binary `Tree A` (containing `C4`) and `Tree B` (pairing `L7.CGACCTTTCTGCGGCA-1` with outside profile `L7.GAGCAGATCGCCAGCA-1`) illustrate a `k <= 2`-constrained equal-score feasibility pair matching identically across all 65 observed scar states (33 single-gain + 32 double-gain = 97 total origins; 194.6871 prior-weighted; note unbounded `Startle` reaches 74 origins by assigning `k = 3` origins to `r1 = 3` and `r23 = 2`).
3. **`3732_Lkb1_T1` — Clade `C5` (5 profiles / 9 cells):** Strictly binary `Tree A` (97 origins) and `Tree B` (100 origins, crossing `C5` with the four-profile sister clade) both fit 100% of observed scars within `<= 2` origins per state.
4. **Direct `k = 1` conflicts & conservative Laplace FWER bounds:** Independently verifies four-profile `k = 1` conflicts on both focal complete matrices (`r5 = 2` vs. `r7 = 2`; `r0 = 5` vs. `r19 = 5`) and reproduces the conservative Laplace Bonferroni FWER bounds (`alpha = 0.05`: 0/4 locked on `3457_Apc_T4_Fam`, leaving `M15` open; 2/11 locked on `3732_Lkb1_T1`: `F9` at `11/1048576` = `1.05e-5` and `G6` at `3.66e-8`, 0 crossing conflicts).
5. **SHA-256 integrity manifest:** Checks every bundled sanitized table and Newick file listed in `sha256_manifest.json`.

## Two-Layer Cohort Summary

- **Layer 1 (Exact `k <= 2` complete-observation audit):** Across 14 independent `k <= 2`-feasible KP-Tracer lineages (861 complete cells, 177 unique profiles; 196 across all 15 rows including subset `3457_Apc_T4`), `122/149` unweighted `Startle v1.1.0` clades (81.9%), `119/149` prior-weighted `Startle` clades (79.9%), `119/149` `Cassiopeia` greedy clades (79.9%), and `44/57` consensus clades (77.2%) are Optional. Forced controls lock in cleanly on `3457_Apc_T3` (1 Forced 41-cell clade across all 5 `k <= 2` trees of 945) and `3732_Lkb1_T1` (3 Forced clades: `F9`, `F4`, `F2`).
- **Layer 2 (Live [`phylo.lineage.scar`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/), 3 to 1,024 rows, Bonferroni FWER `<= 0.05`):**
  - Strict `k = 1`: all `85/85` full-cell KP-Tracer matrices (up to 1,461 unique profiles) and `76/77` complete matrices fail `k = 1`.
  - Empirical-prior clade intervals (Laplace vs. Yang et al. supplied priors): `52/77` vs. `70/77` complete (`46/63` & `60/63` beyond the 14 lineages), `73/81` vs. `80/81` dropout-preserving unique profiles, and `64/65` raw single-cell matrices under Laplace priors (`0` errors; plus `8/8` focal raw supplied runs).
  - Focal & control calibration: `3457_Apc_T4_Fam` keeps `M15` open on complete (`0/4`, FWER 2.00 Laplace / 2.57 supplied) and raw 430×9 (FWER 10.0 / 12.86), while raw 430×9 locks only the 40-cell lineage under Laplace (`1.39e-5`) and both 390-cell (`2.41e-5`) and 40-cell (`4.38e-5`) lineages under supplied priors. Synthetic `12x18` locks `3/3` true clades (`0` conflicts); column-permuted nulls (`seed = 20261220`) lock `0/57`, `0/4`, and `0/24` (`0.0%` FP).

## Reproduce From Upstream Zenodo `5847462`

```bash
python fetch_and_prepare.py --out-dir ./prepared_data
python run_baselines.py \
  --matrix ./prepared_data/complete_matrices/3457_Apc_T4_Fam_complete_profiles.csv \
  --priors-pkl ./prepared_data/raw_trees/3457_Apc_T4_Fam_priors.pkl \
  --startle-bin /path/to/startle \
  --out-dir ./baseline_out
```

## Contents

- `verify_clade_tie.py` — Zero-dependency pure-Python stdlib verifier (MIT License).
- `fetch_and_prepare.py` — Downloads Zenodo `5847462` with SHA-256 verification and regenerates all 15 complete-observation deduplicated matrices.
- `run_baselines.py` — Reproduces `Startle v1.1.0` (`e247f346`) and `Cassiopeia 3.0.0`/`2.1.0` runs on identical matrices.
- `outputs/kptracer_14lineage_k2_summary.csv` — Layer 1 summary across all 14 independent `k <= 2`-feasible lineages (plus primary-only `3457_Apc_T4` reference row).
- `outputs/clade_audit_summary.csv` — Sanitized clade-level audit table for `3457_Apc_T4_Fam` and `3732_Lkb1_T1`.
- `outputs/*_tree_A_with_clade.nwk`, `outputs/*_tree_B_without_clade.nwk`, `outputs/*_spotlight_clade_leaves.txt`, `outputs/*_complete_profiles.csv` — Plain Newick alternative tree pairs, leaf lists, and derived complete-profile matrices (`CC BY 4.0`).
- `cassiopeia_3_0_0_audit.csv`, `cassiopeia_3_0_0_audit.json` — Live `Cassiopeia 3.0.0` (`cas.solver.greedy`, `cas.solver.nj`) parity table across all 15 `k <= 2`-feasible matrices.
- `kptracer_all85_inventory.csv`, `kptracer_all85_k1_conflicts.csv` — Cohort inventory and four-profile `k = 1` conflict counts across all 85 tumors.
- `scar_audit_complete77_{laplace,supplied}.csv`, `scar_audit_dropout81_{laplace,supplied}.csv`, `scar_audit_raw65_laplace.csv`, `scar_audit_focal_raw_supplied.csv`, `scar_audit_strict_k1_{complete77,all85}.csv`, `scar_audit_controls_and_focals.json` — Sanitized live `phylo.lineage.scar` cohort summaries, focal runs, and positive/null controls.
- `citations_verified.json`, `upstream_currency_check.json`, `sha256_manifest.json` — Crossref citation metadata, upstream release check, and bundled SHA-256 manifest.
- `figures/` — Dark-plate PNGs, path-outlined SVGs, SHA-256 manifests, `lixfig.py`, `make_figures.py`, and `README.md`.
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md` — Agent integration notes, reusable workflow skill, and upstream provenance/licensing record.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - API Quickstart: https://lixiviant.ai/docs/quickstart/
  - Phylogenetics Module Index: https://lixiviant.ai/docs/modules/phylogenetics/
- **Upstream Baseline Tools:** `Startle` v1.1.0 / `e247f346` (https://github.com/raphael-group/startle), `Cassiopeia` 3.0.0 & 2.1.0 (https://github.com/YosefLab/Cassiopeia, https://pypi.org/project/cassiopeia-lineage/)
- **Primary Dataset & License:** Yang et al. (*Cell* 2022), `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015), `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051), Zenodo `5847462` (https://zenodo.org/records/5847462, DOI https://doi.org/10.1016/j.cell.2022.04.015, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
