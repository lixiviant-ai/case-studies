# Agent Navigation & Verification Contract

This folder is the sanitized public companion package for:
https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/

## Fast Verification Command

Run this pure-Python standard-library verifier first (0 external dependencies, 0.156 s runtime). It cross-checks every static hook identity, Jacobian ridge, RK4 washout integral, 512-corner global box bound, positive and negative control, efflux regime, cellular CSV audit, Gadd 2017 BET SAR pair, equilibrium peak bound, and SBML SDIRK2 checksum directly from `inputs/` and `results/`:

```bash
python verify_protac_static_alias.py
```

Expected exit code: 0, starting with `VERIFICATION PASSED (pure stdlib, 0 external deps)`.

## Public Lixiviant Workflows Covered

1. `qsp.ternary-pharmacology.v1`: Deterministic PROTAC, molecular glue, and TCE ternary-complex auditing across `open_and_pulsed_washout`, `intracellular_efflux` drug-depot confounding, `cellular_csv` consistency/falsification, `sar_series_audit` pairwise dominance, and `equilibrium_ternary` peak enclosures. Docs: https://lixiviant.ai/docs/modules/systems-biology/ternary-pharmacology/
2. `qsp.audit-sbml-structure.v1`: SBML L3V2 structural, stoichiometric rank, conservation-law, dimensional/volume-scaling, and positivity preflight auditing emitting canonical `verified_ir.json`. Docs: https://lixiviant.ai/docs/modules/systems-biology/audit-sbml-structure/
3. `qsp.compile-model.v1`: Compilation of SBML or `verified_ir.json` into analytical sparse Jacobians ($J_x$, $J_p$), forward sensitivities, adaptive L-stable SDIRK2 reference trajectories, and 6-language simulation exports (SBML XML, Python, Julia, R `deSolve`, MATLAB `ode15s`, `jacobian.json`). Docs: https://lixiviant.ai/docs/modules/systems-biology/compile-model/

## Scope Boundaries

- Mechanistic assay design and biophysical model discrimination only; never cite this package for clinical PK/PD translation or patient dosing.
- Primary comparison anchors Model A (MZ1-BRD4BD2-VHL: $\alpha \in [16, 19.2]$, $E_{\text{total}} \in [9, 11]$ nM, VHL-interface $t_{1/2} \approx 130.5$ s) against its exact 8× static alias Model B ($\alpha \in [2.0, 2.4]$, $E_{\text{total}} \in [72, 88]$ nM, $t_{1/2} \approx 16.3$ s). Report conservative floor-truncated worst-case ratios: at least 2.41× (2.419× exact, 7.11× midpoint) for $N_{CE}$ and at least 2.82× for $N_T$. The $f = 0$ positive control stays at least 2.33× ($N_{CE}$) and at least 2.76× ($N_T$), and both identical-regime and 1.25× weak-alias nulls yield 0 of 4 false separations.
- Full 4-species finite-rate mass-action ODEs deviate from the rapid-equilibrium hook ($\sigma = 1$) by 0.35 pp at 30 nM (0.35 to 3.52 pp over 0.1 to 5,000 nM). Steady-state [C_E]_ss is 8.04× higher in Model B (24.98 vs. 3.11 nM), so bench execution requires either a free-VHL chase (VH298) or E3-occupancy normalization.
- Washout bounds model a single frozen-target (`washout_target` of 2 nM) episode without ligase turnover, and cellular CSV inputs are synthetic model-anchored benchmarks. Uncorrelated interval division widens raw `feasible_dmax_enclosure` ([0.464, 1.933], 128-corner [0.931, 0.960]) and `dose_inflation_ratio` ([0.970, 1.354], true ratio at least 1.0). BET SAR uses Gadd 25 °C ITC full-SEM boxes (8 of 28 strict pairs, 6 of 15 wild-type; point-$K_A/K_B$ CSV intake 8 of 15 wild-type), where Roy et al. (2019) note an ITC-versus-SPR discrepancy for `Brd2BD2_WT`.
- All staged inputs, scripts, tables, and figures are strictly public and openly attributed. Do not infer undocumented API internals from this folder.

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
