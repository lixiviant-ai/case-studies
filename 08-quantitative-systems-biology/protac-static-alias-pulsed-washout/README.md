# Identical static hook curves, opposite washout durability: settled by pulsed degrader kinetics

Companion code, public biophysical inputs, SBML L3V2 washout model, sanitized outputs, dark-plate figures, and standalone zero-dependency verification script for the Lixiviant Systems Biology analysis:
https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/

## What this benchmark demonstrates

Under rapid-equilibrium four-edge binding with neutral binary shielding ($\sigma = 1$) and excess E3 ligase, ternary cooperativity ($\alpha$) and active E3 ligase concentration ($E_{\text{total}}$) enter the steady-state PROTAC hook curve solely through their product $\alpha E_{\text{total}}$. Anchored to published ITC and SPR constants for the VHL-recruiting BET degrader MZ1 targeting BRD4BD2 (Gadd et al., 2017; Roy et al., 2019), this companion package audits two paired uncertainty boxes plus real bench confounders:

- **Model A (MZ1-BRD4BD2 cooperative slow-off):** $\alpha \in [16, 19.2]$, $E_{\text{total}} \in [9, 11]$ nM, VHL-interface ternary dissociation half-life $t_{1/2} \in [102.7, 166.4]$ s (midpoint 130.5 s).
- **Model B (8× static alias, fast-off):** $\alpha \in [2.0, 2.4]$, $E_{\text{total}} \in [72, 88]$ nM, VHL-interface ternary dissociation half-life $t_{1/2} \in [12.8, 20.8]$ s (midpoint 16.3 s), holding all other binding and catalytic parameters identical.

Across 0.01 nM to 100 µM (1,000 doses × 200 paired draws), paired realizations produce identical steady-state hook curves ($\max |\Delta| < 10^{-12}$, midpoint $D_{\max} = 94.83\%$, 128-corner range 93.08% to 96.04%, $d^* = 31.46$ nM). Exact $DC_{50}$ is 0.176 nM (left-flank 4PL 0.161 nM), $Hook_{50}$ is 5,609.5 nM, static Jacobian rank is 1 of 5, and noisy profile likelihood gives $\max \Delta\chi^2 = 9.95 \times 10^{-14}$. Calibrated $-4.5$ nM VHL competition overlaps across $\pm 7\text{–}10\%$ uncertainty ([0.0392, 0.1267] vs. [0.0323, 0.0882]). Synthetic model-anchored static cellular CSV curves also pass Model A and Model B identically (16 surviving sub-boxes each), while a discordant 40%-$D_{\max}$ curve is falsified with 0 sub-boxes.

Live Lixiviant workflows resolve the mechanism and audit downstream confounders:

- **`qsp.ternary-pharmacology.v1` (`open_and_pulsed_washout`):** Separates Model A from Model B with zero overlap on pulsed washout per loaded E3 ($N_{CE}$: [0.0475, 0.1384] vs. [0.0066, 0.0196], gap 0.0279, at least 2.41× worst-case, 2.419× exact, 7.11× midpoint) and per ternary complex ($N_T$: [0.1229, 0.3066] vs. [0.0171, 0.0435], gap 0.0794, at least 2.82× worst-case). Exhaustive 512-corner ODEs span [0.0521, 0.1248] vs. [0.0072, 0.0180] for $N_{CE}$ and [0.1365, 0.2564] vs. [0.0187, 0.0373] for $N_T$, whereas 2,000 Monte Carlo draws cover only 70.8% of Model A $N_{CE}$ width. The $f = 0$ zero-retention control stays disjoint (at least 2.33× on $N_{CE}$, at least 2.76× on $N_T$), and both negative controls (identical regime and 1.25× weak alias) yield 0 of 4 false separations each.
- **`qsp.ternary-pharmacology.v1` (`intracellular_efflux`):** Classifies 3 efflux regimes against Model A's intrinsic ternary ratchet ([0.1229, 0.3066]): fast clearance stays ratchet-dominated (gap 0.1094), intermediate efflux overlaps ([0.0313, 0.3779]), and slow lipophilic depot ([0.3134, 3.2393] > 0.3066) flags depot confounding requiring an E3-ligand chase such as VH298.
- **`qsp.ternary-pharmacology.v1` (`sar_series_audit` & `equilibrium_ternary`):** Across all 8 published Gadd et al. (2017) Table 1 BET complexes (6 wild-type + 2 interface mutants, full-SEM ITC boxes), only 8 of 28 pairs separate strictly (6 of 15 wild-type; 8 of 15 under point-$K_A/K_B$ CSV intake). In particular, `Brd4BD2_WT` ([0.658, 1.616] nM) overlaps `Brd3BD2_WT` ([0.329, 1.821] nM) despite a 21.7× Roy et al. (2019) SPR half-life gap (130 s vs. 6 s). Equilibrium bounds on MZ1-BRD4BD2-VHL give `free_peak` [28.98, 33.94] nM and cooperativity-independent `peak_total` [32.92, 39.25] nM.
- **`qsp.audit-sbml-structure.v1` and `qsp.compile-model.v1`:** Audit the 3-species, 6-reaction SBML L3V2 washout chain (`inputs/mz1_brd4bd2_washout_chain.sbml.xml`, 0 dimensional or positivity issues) and emit `verified_ir.json`. Compilation exports 6 simulation targets (SBML XML, Python, Julia, R `deSolve`, MATLAB `ode15s`, `jacobian.json`) and matches exact turnover via adaptive SDIRK2 (`P_deg` at 1 h = 0.081106 nmol).

![Two-panel dark chart of MZ1-BRD4BD2-VHL (alpha 16-19.2, VHL 9-11 nM) versus its 8x static alias (alpha 2.0-2.4, VHL 72-88 nM). Panel A shows superposed steady-state BRD4 hook curves from 0.01 nM to 100 uM (max difference below 10^-12, Dmax 94.8%, d* 31.5 nM, static Jacobian rank 1/5). Panel B shows strictly disjoint post-washout catalytic trajectories per loaded E3 ligase across 512 exact corners and 2,000 Monte Carlo draws (70.8% width), bounded by 0.0475 to 0.1384 versus 0.0066 to 0.0196 (gap 0.0279, at least 2.41x worst-case, 2.419x exact, 7.11x midpoint).](figures/protac-static-alias-hero.png)

![Three-panel dark chart of PROTAC washout confounders, BET ternary SAR dominance, and control calibration. Panel A compares intracellular drug-depot events across three efflux regimes against the intrinsic MZ1-BRD4BD2 ternary ratchet (0.1229 to 0.3066): fast clearance (0.0013 to 0.0135) stays ratchet-dominated (gap 0.1094), intermediate efflux (0.0313 to 0.3779) overlaps, and slow lipophilic depot (0.3134 to 3.2393) exceeds 0.3066 (depot-confounded). Panel B shows Gadd 2017 BET ITC ternary peak intervals across eight complexes (8/28 strict pairs, 6/15 wild-type), where Brd4BD2_WT (0.658 to 1.616 nM) overlaps Brd3BD2_WT (0.329 to 1.821 nM) despite a 21.7x Roy 2019 SPR half-life gap (130 s vs. 6 s). Panel C shows per-loaded-E3 washout intervals across four controls: primary 8x alias (at least 2.41x) and f=0 zero-retention (at least 2.33x) separate cleanly, while 1.25x weak-alias and identical-regime nulls overlap with 0/4 false separations each.](figures/protac-static-alias-square.png)

## Quick 0.156 s independent verification (zero external dependencies)

```bash
python verify_protac_static_alias.py
```

`verify_protac_static_alias.py` uses only the Python standard library (0 external packages, no API key required) and runs all 8 checks from `inputs/` against `results/`. It verifies static hook identity (500 doses × 100 draws), rank-1 static Jacobian, pure-Python RK4 agreement with exact washout integrals, and exhaustive 512-corner extrema for primary and $f = 0$ controls. It also confirms 0 of 4 false separations across both null controls, 3 efflux regimes, 3 cellular CSV curves, all 8 Gadd 2017 BET SAR intervals and strict pairs, `equilibrium_ternary` bounds, and the SBML SDIRK2 `P_deg` 1 h reference value.

To reproduce the SciPy/NumPy static hook baseline, 4PL fit, profile-likelihood sweep, 2,000-draw Monte Carlo comparison, and full 4-species mass-action ODE check:

```bash
pip install numpy scipy
python run_static_hook_baseline.py
```

## Directory layout

- `verify_protac_static_alias.py`: Pure-Python standard-library verifier (0.156 s runtime).
- `run_static_hook_baseline.py`: SciPy/NumPy 4PL, profile-likelihood, 2,000-draw MC, 512-corner, and full 4-species mass-action baseline script.
- `inputs/`: Sanitized JSON request payloads (`pulsed_washout_request.json`, `pulsed_washout_f0_control.json`, `null_identical_regime.json`, `null_weak_alias_1p25x.json`, `efflux_*.json`, `cellular_curve_*.json`, `sar_gadd2017_bet_series.json`, `equilibrium_mz1_brd4bd2.json`) and SBML L3V2 model (`mz1_brd4bd2_washout_chain.sbml.xml`).
- `results/`: Sanitized CSV and JSON output tables (`probe_discrimination.csv`, `efflux_confounder_audit.csv`, `cellular_curve_audit.csv`, `sar_gadd2017_dominance.csv`, `sar_gadd2017_strict_pairs.csv`, `static_hook_curve.csv`, `washout_trajectories.csv`, `baseline_summary.json`, `equilibrium_ternary_summary.json`, `sbml_compile_summary.json`).
- `figures/`: Dark-plate hero (1600x900) and square (1600x1600) PNGs, path-outlined SVGs, SHA-256 JSON manifests, `render_figures.py`, `lixfig.py`, and `figures/README.md`.
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`, and `sha256_manifest.json`: Agent contract, reusable audit skill, literature provenance, and file integrity digests.

## Scope and limitations

This repository is strictly for mechanistic research and bench assay design, not clinical PK/PD modeling or patient dosing. Full 4-species finite-rate mass-action ODEs deviate from the rapid-equilibrium hook by 0.35 percentage points at 30 nM (0.35 to 3.52 pp across 0.1 to 5,000 nM, inside $\pm 5\%$ noise). Because steady-state [C_E]_ss is 8.04× higher in Model B (24.98 vs. 3.11 nM), bench washout requires VH298 chase or E3-occupancy normalization. Washout bounds model a single frozen-target (`washout_target` of 2 nM) clearance episode without ligase turnover, and cellular CSV benchmarks are synthetic and model-anchored. Uncorrelated interval division widens raw `feasible_dmax_enclosure` ([0.464, 1.933], 128-corner [0.931, 0.960]) and `dose_inflation_ratio` ([0.970, 1.354], true ratio at least 1.0), and Gadd 25 °C ITC intervals differ from Roy SPR kinetics on `Brd2BD2_WT`.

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
