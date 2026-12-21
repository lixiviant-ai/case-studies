# LC-MS Ion-Suppression Sign Reversals and Pathway Thermodynamics

Public companion archive for [Peak area rose while concentration fell: settled by chromatographic shift](https://lixiviant.ai/analyses/lcms-suppression-sign-reversals/).

## What Is in This Folder

- `inputs/msv000083353_nist_tomato_c18.tsv`: MS1 EIC peak areas (+/-20 ppm, +/-0.18 min trapezoidal AUC), TIC, PQN, and 0.5 uM amitriptyline internal-standard values (all-3 and clean `r2,r3` means) for 16 MS2-verified features on standard `C18` in MassIVE `MSV000083353` (Bruker maXis II qTOF, CC0 1.0, Nothias and Dorrestein lab 2019; qTOF companion to Orbitrap `MSV000083306` in Tripathi et al., 2021), including the chemically distinct Window 5 anchor `DG(18:2/18:3)` [M+H]+ (m/z 615.498, RT 14.14 min).
- `inputs/msv000083353_c18rtshift_check.tsv`: Independent same-vial chromatographic shift peak areas and apex retention times on orthogonal `C18RTshift` and `C18polar`.
- `inputs/msv000083353_c18_15inj_peaks.csv`: Wide 15-injection `C18` peak table formatted for direct CSV ingestion by `metabocert.workflow.lcms_to_thermodynamics`.
- `inputs/lcms_suppression_panel.json`, `inputs/lcms_suppression_params.json`, and `inputs/lcms_suppression_params_clean_r2r3.json`: Documented request files for `metabocert.workflow.lcms_to_thermodynamics` (`mode: "suppression_audit"`) across all-3 and clean `r2,r3` replicates.
- `inputs/central_carbon_model.json` and `inputs/central_carbon_params.json`: Documented request files for `metabocert.workflow.lcms_to_thermodynamics` (`mode: "thermodynamics"`) on the 10-step *E. coli* EMP glycolysis model (21 species, 14 reactions; pH 7.5, I = 0.25 M, T = 298.15 K, RT = 2.479 kJ/mol; Noor et al., 2014; Bennett et al., 2009).
- `suppression_audit_summary.csv`: Side-by-side comparison across all 23 `C18` transitions (22 volumetric downward steps plus 1 censored upward step), reporting Raw AUC, TIC, PQN, amitriptyline IS, and sequential run-order IS drift regression symmetrically on all-3 and clean `r2,r3` replicates alongside Lixiviant `C18`-only intervals and orthogonal `C18RTshift` / `C18polar`.
- `replicate_level_audit_summary.csv`: Unified 15-injection replicate audit across 154 single-injection pairs (17/18 `DG` forced, 1/1 `Feruloyltyramine r2` forced, 0/15 monotonic false positives, 0/100 clean same-level null false positives, 7/20 `r1`-dip calls).
- `suppression_threshold_summary.csv`: Exact analyte-to-anchor coupling mismatch breakdown thresholds (rho*) for `DG(18:3/18:3)` `pk1` and `pk2` under exact-anchor, +/-5% both-ion, and saturation (k = 0.1) models, plus the n = 1 same-level null (0/100 r2 vs. r3, rho* = 1.000).
- `shared_drift_summary.csv`: Sequential 15-injection shared-drift audit via `metabocert.shared-drift.v1` (K* = 3/14 cross-level, 0/40 clean null, 1/10 `r1`-dip).
- `thermodynamic_mdf_summary.csv`, `thermodynamic_dg0_sensitivity.csv`, and `produce_mdf_summary.csv`: Reaction-level driving forces, Stage-0 `standard_affinity_rt_intervals` sensitivity (0.0 to +/-2.0 kJ/mol; Stage-0 window-robust +4.58 to +2.58 kJ/mol, 8/8 vertices positive), and `metabocert.produce.mdf` comparisons (naive 50/50 -5.35 kJ/mol vs. Stage-1 verified box +4.75 kJ/mol vs. physiological box +9.28 kJ/mol).
- `citations_verified.json`: Crossref and DataCite provenance records for all 15 cited datasets and papers.
- `run_msv000083353_baseline.py`: Zero-dependency Python 3 script reproducing all five `C18` baselines (all-3 and clean `r2,r3`) and orthogonal chromatography checks from `inputs/*.tsv`.
- `verify_esi_reversal.py`: Zero-dependency Python 3 standard-library verifier recomputing every primary ratio, closed-form anchor bound, coupling threshold `rho*`, EMP dilution suppression factor, and reaction driving force in under 1 second.
- `figures/`: Dark-plate publication figures (`lcms-suppression-sign-reversals-hero.png` and `lcms-suppression-sign-reversals-thermodynamics.png`), path-outlined SVGs, `lixfig.py` manifests (`audit == []`), `render_figures.py`, and `figures/README.md`.
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`, and `sha256_manifest.json`: Agent rules, operational checklist, dataset provenance, and SHA-256 digests.

## Quick Verification

```bash
python run_msv000083353_baseline.py
python verify_esi_reversal.py
```

Both scripts require only the Python 3 standard library and exit with code 0.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/lcms-suppression-sign-reversals/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/09-metabolomics/lcms-suppression-sign-reversals
- **Lixiviant Platform & MCP:** [Workflow Catalog](https://lixiviant.ai/workflows) · [MCP Integration](https://lixiviant.ai/mcp) · [MCP Docs](https://lixiviant.ai/docs/mcp/) · [Quickstart](https://lixiviant.ai/docs/quickstart/)
- **Lixiviant Workflows:**
  - `metabocert.workflow.lcms_to_thermodynamics`: https://lixiviant.ai/docs/modules/metabolomics/lcms-to-thermodynamics/
  - `metabocert.shared-drift.v1`: https://lixiviant.ai/docs/modules/metabolomics/shared-drift/
  - `metabocert.produce.mdf`: https://lixiviant.ai/docs/modules/metabolomics/produce-mdf/
- **Upstream Baseline Tools:** `MZmine` 4.11.15 (https://github.com/mzmine/mzmine), `xcms` 4.12.0 / Bioconductor 3.24 (https://bioconductor.org/packages/release/bioc/html/xcms.html), `MS-DIAL` 5.5.261105 (https://github.com/systemsomicslab/MsdialWorkbench), `MetaboAnalystR` 4.2.0 (https://github.com/xia-lab/MetaboAnalystR), `equilibrator-api` 0.9.0 (https://gitlab.com/equilibrator/equilibrator-api), `scipy` 1.18.1 (https://scipy.org/), `statsmodels` 0.15.0 (https://www.statsmodels.org/)
- **Primary Datasets & Licenses:** MassIVE `MSV000083353` (Nothias and Dorrestein lab, 2019; https://doi.org/10.25345/C5SK6S; https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000083353; CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/; qTOF companion to Orbitrap `MSV000083306` in Tripathi et al., *Nature Chemical Biology* 2021, https://doi.org/10.1038/s41589-020-00677-3); NIST SRM 1950 (Simón-Manso et al., *Analytical Chemistry* 2013, https://doi.org/10.1021/ac402503m); *E. coli* EMP glycolysis (Noor et al., *PLOS Computational Biology* 2014, https://doi.org/10.1371/journal.pcbi.1003483, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/; Bennett et al., *Nature Chemical Biology* 2009, https://doi.org/10.1038/nchembio.186)
