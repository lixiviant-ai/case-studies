---
name: lcms-suppression-and-thermodynamics-audit
description: Audit untargeted and semi-targeted LC-MS peak tables (MZmine, xcms, MS-DIAL, Skyline) for local ESI ion-suppression sign reversals, anchor-coupling breakdown margins, sequential injection-order drift, and downstream pathway MDF distortion.
---

# LC-MS Ion-Suppression and Pathway Thermodynamics Audit Checklist

Use this skill whenever analyzing LC-MS metabolomics peak tables across distinct matrix compositions, partial injection dips, or metabolic pathway thermodynamic feasibility models with censored or isomer-pooled metabolites.

## Step-by-Step Procedure

1. **Inspect raw injections for chromatogram-wide spray dips and run symmetric baselines:**
   Extract MS1 peak areas from `MZmine` 4.11.15, `xcms` 4.12.0, or `MS-DIAL` 5.5.261105 and inspect per-injection total signal before averaging. When partial spray dips exist (such as `19419.mzML` and `19427.mzML` in `MSV000083353`), evaluate Raw AUC, TIC, PQN, internal-standard scaling, and sequential run-order IS drift regression symmetrically on both all replicates and clean replicates. Never mix an all-replicate PQN baseline with a clean-replicate IS baseline.
2. **Audit retention-window suppression sign reversals (`metabocert.workflow.lcms_to_thermodynamics`, `mode: "suppression_audit"`):**
   Upload either group JSON inputs or a wide multi-injection CSV `peaks` table directly to `metabocert.workflow.lcms_to_thermodynamics` (https://lixiviant.ai/docs/modules/metabolomics/lcms-to-thermodynamics/) with one retention-matched anchor per window (spiked internal standard mix or two-point pooled-QC serial dilution) and explicit measurement error (e.g., 5%). Verify positive controls (both `DG(18:3/18:3)` peaks on `MSV000083353`; 17/18 single-injection pairs and 1/1 `Feruloyltyramine r2`) alongside negative controls (0/15 monotonic FP, 0/100 clean same-level null FP, 0 false calls on uncalibrated wide CSV input).
3. **Measure exact coupling-mismatch breakdown margins (`mode: "suppression_threshold"`):**
   Run `mode: "suppression_threshold"` on every flagged reversal to compute the per-sample coupling mismatch rho* (and cross-sample factor rho*^2) under exact-anchor, +/-5% both-ion, and detector-saturation (k = 0.1) models. Include an n = 1 same-level null control (rho* = 1.000). Flag tight margins explicitly (for example, clean DG `pk2` rho* = 1.017 under +/-5% both-ion error vs. 1.069 exact anchor) and plan orthogonal chromatographic validation (`C18RTshift`) where needed.
4. **Separate chromatogram-wide injection drift from local matrix nonlinearity (`metabocert.shared-drift.v1`):**
   Submit sequential run-order contrasts anchored to a constant spiked standard to `metabocert.shared-drift.v1` (https://lixiviant.ai/docs/modules/metabolomics/shared-drift/). Confirm K* = 0 on clean same-level nulls (0/40 on `MSV000083353`), quantify cross-level minimum joint calls (K* = 3/14), and distinguish spray-dip pairs (1/10 on DG `pk2` only) from window-local matrix suppression.
5. **Audit pathway MDF under suppression, censoring, isomer pools, and standard-affinity intervals (`mode: "thermodynamics"` and `metabocert.produce.mdf`):**
   Pass pathway stoichiometry, physiological bounds, dilution-anchored window observations, in-source hydrolysis rates, censored channels (BPG), and unresolved isomer pools (TP = DHAP + GAP) to `metabocert.workflow.lcms_to_thermodynamics` (`mode: "thermodynamics"`, https://lixiviant.ai/docs/modules/metabolomics/lcms-to-thermodynamics/). Cross-check naive, verified, and physiological concentration boxes in `metabocert.produce.mdf` (https://lixiviant.ai/docs/modules/metabolomics/produce-mdf/). Separate Stage-0 retention-window-coupled `standard_affinity_rt_intervals` bounds (window-robust +4.58 to +2.58 kJ/mol across 0 to +/-2.0 kJ/mol, all 8 of 8 window-box corners positive) from nominal-affinity Stage-1 `pooled_mdf` (+4.75 kJ/mol, exact optimum) and nominal `raw_joint_point` (+1.990 kJ/mol, crossing zero at -2.0 kJ/mol). Execute only the minimal targeted 13C calibration panel (TP only, cost 1 vs. 10).

## Reference Verification Script

Run `python verify_esi_reversal.py` (< 1 s, Python 3 standard library only) and `python run_msv000083353_baseline.py` inside `09-metabolomics/lcms-suppression-sign-reversals` to reproduce every baseline, closed-form anchor bound, coupling threshold `rho*`, shared-drift summary, and EMP glycolysis driving force.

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
