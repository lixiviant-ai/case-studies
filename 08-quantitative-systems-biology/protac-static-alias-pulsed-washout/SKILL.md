---
name: audit-protac-static-alias-washout
description: Audit static PROTAC cooperativity-vs-E3 degeneracy, intracellular lipophilic drug-depot confounding, cellular dose-response CSV falsification, BET ITC SAR dominance, and SBML L3V2 washout codegen using Lixiviant QSP workflows and offline verification.
---

# Auditing PROTAC Static Aliases, Efflux Depots, and Ternary SAR

Use this skill when a targeted protein degradation program ranks leads from steady-state $DC_{50}$/$D_{\max}$ hook curves or static ITC peaks. It checks whether cooperativity ($\alpha$) and cellular E3 abundance ($E_{\text{total}}$) are aliased, whether lipophilic drug retention confounds washout durability, and which bench assay settles the mechanism.

## Step 1: Run the Offline Zero-Dependency Verifier

```bash
python verify_protac_static_alias.py
```

Confirm `VERIFICATION PASSED (pure stdlib, 0 external deps)` (exit code 0, ~0.16 s) before citing any bound or table from `results/probe_discrimination.csv`, `results/efflux_confounder_audit.csv`, `results/cellular_curve_audit.csv`, `results/sar_gadd2017_dominance.csv`, `results/equilibrium_ternary_summary.json`, or `results/sbml_compile_summary.json`.

## Step 2: Check Static Indistinguishability and Select a Resolving Assay

1. **Test static hook identifiability before refitting:** Run `run_static_hook_baseline.py` to check static Jacobian rank (1 of 5 on $[\log\alpha, \log E_{\text{total}}, \log k_3, \log k_4, f]$), nonlinear profile likelihood, and full 4-species mass-action steady state. If steady-state target differences stay inside cellular assay noise (0.35 to 3.52 pp across 0.1 to 5,000 nM), denser static dose grids will not separate $\alpha$ from $E_{\text{total}}$.
2. **Audit dynamic washout probes and controls on `qsp.ternary-pharmacology.v1`:** Submit paired uncertainty boxes to https://lixiviant.ai/docs/modules/systems-biology/ternary-pharmacology/ in `open_and_pulsed_washout` mode. Check both $N_{CE}$ (requiring E3-occupancy normalization) and $N_T$ (isolated via excess inert E3-ligand chase such as VH298 because [C_E]_ss scales with $E_{\text{total}}$), alongside an $f = 0$ sensitivity control and weak-alias/identical null checks.
3. **Screen for intracellular drug-depot confounding and SAR overlap:** Supply `intracellular_efflux` rates and retention fractions to separate ternary-ratchet durability from slow lipophilic membrane retention (which exceeds the intrinsic ratchet when depot events surpass the upper ratchet bound). Use `cellular_csv` to falsify discordant steady-state dose-response curves, and run `sar_series_audit` under full-SEM ITC boxes to identify overlapping pairs (such as `Brd4BD2_WT` vs. `Brd3BD2_WT`) that require kinetic SPR or washout assays rather than static peak rankings.
4. **Preflight and compile SBML washout models for simulation handoff:** Submit SBML L3V2 models to `qsp.audit-sbml-structure.v1` (https://lixiviant.ai/docs/modules/systems-biology/audit-sbml-structure/) to verify stoichiometry, units, and positivity and emit `verified_ir.json`. Pass `verified_ir.json` into `qsp.compile-model.v1` (https://lixiviant.ai/docs/modules/systems-biology/compile-model/) to export Python, Julia, R `deSolve`, and MATLAB `ode15s` code with analytical Jacobians and an adaptive SDIRK2 trajectory checksum.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/
- **Lixiviant Workflows:**
  - `qsp.ternary-pharmacology.v1`: https://lixiviant.ai/docs/modules/systems-biology/ternary-pharmacology/
  - `qsp.audit-sbml-structure.v1`: https://lixiviant.ai/docs/modules/systems-biology/audit-sbml-structure/
  - `qsp.compile-model.v1`: https://lixiviant.ai/docs/modules/systems-biology/compile-model/
- **Workflow Catalog & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/08-quantitative-systems-biology/protac-static-alias-pulsed-washout
- **Upstream Baseline Tools:** `SciPy` 1.17.0 (PyPI latest 1.18.1, https://scipy.org/), `NumPy` 2.4.0 (PyPI latest 2.5.5, https://numpy.org/), `Tellurium` 2.2.13.1 (https://tellurium.readthedocs.io/), `copasi-basico` 0.93 (https://basico.readthedocs.io/), `PySB` 1.17.0 (https://pysb.org/), `pyPESTO` 0.8.0 (https://pypesto.readthedocs.io/)
- **Primary Dataset & Literature:** Gadd et al. (2017), PDB 5T35 (https://www.rcsb.org/structure/5T35, PMC5392356 https://pmc.ncbi.nlm.nih.gov/articles/PMC5392356/, DOI https://doi.org/10.1038/nchembio.2329); Roy et al. (2019), PMC6423499 (https://pmc.ncbi.nlm.nih.gov/articles/PMC6423499/, DOI https://doi.org/10.1021/acschembio.9b00092, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Riching et al. (2018) (https://doi.org/10.1021/acschembio.8b00692); Ottis et al. (2019) (https://doi.org/10.1021/acschembio.9b00525); Douglass et al. (2013) (https://doi.org/10.1021/ja311795d); Bartlett & Gilbert (2021) (https://doi.org/10.1007/s10928-020-09722-z) and (2022) (https://doi.org/10.1039/d2cs00114d); Zengerle et al. (2015) (https://doi.org/10.1021/acschembio.5b00216); Virtanen et al. & SciPy 1.0 Contributors (2020) (https://doi.org/10.1038/s41592-019-0686-2)
