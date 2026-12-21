# Data Provenance & Parameter Derivation

All biophysical parameter boxes in `inputs/*.json` and rate constants in `inputs/mz1_brd4bd2_washout_chain.sbml.xml` are anchored to open peer-reviewed literature on the VHL-recruiting BET degrader MZ1 targeting BRD4BD2 and related BET bromodomains. Consistent physical units apply throughout the JSON payloads: concentrations in nM, time in min, bimolecular association rates in $\text{nM}^{-1}\text{min}^{-1}$, and first-order dissociation or turnover rates in $\text{min}^{-1}$. The SBML Level 3 Version 2 washout chain uses explicit `nanomole` substance units and `second` time units inside a unit-volume (`cell` size 1) compartment.

## Primary Literature Sources (All 9 Crossref-Verified)

1. **Gadd, M. S., Testa, A., Lucas, X., Chan, K.-H., Chen, W., Lamont, D. J., Zengerle, M., & Ciulli, A. (2017).** *Structural basis of PROTAC cooperative recognition for selective protein degradation.* Nature Chemical Biology, 13(5), 514–521. https://doi.org/10.1038/nchembio.2329 (PDB 5T35: https://www.rcsb.org/structure/5T35; PMC5392356: https://pmc.ncbi.nlm.nih.gov/articles/PMC5392356/).
   - Binary ITC affinity of MZ1 for BRD4BD2: $K_P = 15 \pm 1$ nM, giving box [14, 16] nM.
   - Binary ITC affinity of MZ1 for VCB (VHL-Elongin C-Elongin B): $K_E = 66 \pm 6$ nM, giving box [60, 72] nM.
   - Positive ternary cooperativity for VCB:MZ1:BRD4BD2: $\alpha = 17.6$, giving Model A box [16, 19.2] ($\pm 9.1\%$).
   - Weakly cooperative bromodomain baseline ($\alpha \approx 2.3$): anchors Model B exact 8× reciprocal alias $\alpha' = \alpha / 8 \in [2.0, 2.4]$ (midpoint 2.2).
   - Table 1 25 °C ITC constants across all 8 BET complexes (6 wild-type: `Brd4BD2_WT`, `Brd3BD2_WT`, `Brd3BD1_WT`, `Brd4BD1_WT`, `Brd2BD1_WT`, `Brd2BD2_WT`; 2 interface mutants: `Brd2BD1_KEA`, `Brd4BD2_QVK`) anchor `inputs/sar_gadd2017_bet_series.json` with full-SEM cooperativity bounds ($10^{\Delta pK_d \pm \text{SEM}}$).

2. **Roy, M. J., Winkler, S., Hughes, S. J., Whitworth, C., Galant, M., Farnaby, W., Rumpel, K., & Ciulli, A. (2019).** *SPR-Measured Dissociation Kinetics of PROTAC Ternary Complexes Influence Target Degradation Rate.* ACS Chemical Biology, 14(3), 361–368. https://doi.org/10.1021/acschembio.9b00092 (PMC6423499: https://pmc.ncbi.nlm.nih.gov/articles/PMC6423499/; CC BY 4.0: https://creativecommons.org/licenses/by/4.0/).
   - SPR dissociative half-life of VCB:MZ1:BRD4BD2 ternary complex: $t_{1/2} = 130$ s ($k_{\text{off}} \approx 0.32\text{ min}^{-1}$).
   - With $k_3 \in [0.08, 0.09]\text{ nM}^{-1}\text{min}^{-1}$, detailed balance $k_{-3} = k_3 K_E / \alpha$ yields [0.250, 0.405] $\text{min}^{-1}$ ($t_{1/2} \in [102.7, 166.4]$ s, midpoint 130.5 s) for Model A and [2.000, 3.240] $\text{min}^{-1}$ ($t_{1/2} \in [12.8, 20.8]$ s, midpoint 16.3 s) for Model B.
   - Table 1 SPR half-lives for BET wild-type complexes (`Brd4BD2_WT` 130 s, `Brd3BD2_WT` 6 s, `Brd2BD2_WT` 67.4 s, and BD1 complexes $< 0.7$ s) populate `results/sar_gadd2017_dominance.csv`, including the published ITC-versus-SPR discrepancy noted for `Brd2BD2_WT`.

3. **Riching, K. M., Mahan, S., Corona, C. R., McDougall, M., Vasta, J. D., Robers, M. B., Urh, M., & Daniels, D. L. (2018).** *Quantitative Live-Cell Kinetic Degradation and Mechanistic Profiling of PROTAC Mode of Action.* ACS Chemical Biology, 13(9), 2758–2770. https://doi.org/10.1021/acschembio.8b00692
   - Live-cell HiBiT-BRD4 kinetic degradation benchmarks ($D_{\max} \approx 90\text{–}96\%$, nanomolar optimum, durable depletion for MZ1 vs. faster rebound for weak-cooperativity degraders).

4. **Ottis, P., Palladino, C., Thienger, P., Britschgi, A., Heichinger, C., Berrera, M., Julien-Laferriere, A., Roudnicky, F., Kam-Thong, T., Bischoff, J. R., Martoglio, B., & Pettazzoni, P. (2019).** *Cellular Resistance Mechanisms to Targeted Protein Degradation Converge Toward Impairment of the Engaged Ubiquitin Transfer Pathway.* ACS Chemical Biology, 14(10), 2215–2223. https://doi.org/10.1021/acschembio.9b00525
   - Documents wide cellular variation in active E3 ubiquitin ligase expression across tumor lineages, motivating the 8× reciprocal $E_{\text{total}}$ comparison ([9, 11] nM in Model A vs. [72, 88] nM in Model B).

5. **Douglass, E. F., Miller, C. J., Sparer, G., Shapiro, H., & Spiegel, D. A. (2013).** *A Comprehensive Mathematical Model for Three-Body Binding Equilibria.* Journal of the American Chemical Society, 135(16), 6092–6099. https://doi.org/10.1021/ja311795d (PMC3717292: https://pmc.ncbi.nlm.nih.gov/articles/PMC3717292/).
   - Establishes the exact closed-form three-body ternary equilibrium and hook-effect equations audited in `equilibrium_ternary` and `sar_series_audit`.

6. **Bartlett, D. W., & Gilbert, A. M. (2021).** *A kinetic proofreading model for bispecific protein degraders.* Journal of Pharmacokinetics and Pharmacodynamics, 48(1), 149–163. https://doi.org/10.1007/s10928-020-09722-z
   - Guides basal target turnover ($k_{\text{deg}} \in [0.0028, 0.0032]\text{ min}^{-1}$, $t_{1/2} \approx 3.85$ h; $k_{\text{syn}} \in [0.0056, 0.0064]\text{ nM min}^{-1}$, baseline $P_0 \approx 2.0$ nM) and ternary catalytic rate ($k_{\text{cat}} \in [0.09, 0.11]\text{ min}^{-1}$).

7. **Bartlett, D. W., & Gilbert, A. M. (2022).** *Translational PK–PD for targeted protein degradation.* Chemical Society Reviews, 51(9), 3477–3486. https://doi.org/10.1039/d2cs00114d
   - Contextualizes translational E3-abundance dependence and washout durability boundaries.

8. **Zengerle, M., Chan, K.-H., & Ciulli, A. (2015).** *Selective Small Molecule Induced Degradation of the BET Bromodomain Protein BRD4.* ACS Chemical Biology, 10(8), 1770–1777. https://doi.org/10.1021/acschembio.5b00216
   - Original disclosure of MZ1 and selective VHL-mediated BRD4 degradation.

9. **Virtanen, P., Gommers, R., Oliphant, T. E., et al., & SciPy 1.0 Contributors (2020).** *SciPy 1.0: fundamental algorithms for scientific computing in Python.* Nature Methods, 17(3), 261–272. https://doi.org/10.1038/s41592-019-0686-2
   - Baseline ODE (`solve_ivp` RK45/Radau) and nonlinear least-squares / 4PL fitting stack (`SciPy` 1.17.0, PyPI latest 1.18.1).

## Protocol, Controls & Synthetic Benchmark Disclosure

- **Primary Protocol (`inputs/pulsed_washout_request.json`):** `pulse_dose` of 30 nM (near $d^* = 31.46$ nM), `washout_target` of 2 nM, `sigma` of 1, and post-catalytic retention `f` in [0.75, 0.85].
- **Controls:** Positive zero-retention control (`inputs/pulsed_washout_f0_control.json`, $f = 0$) preserves strict separation (at least 2.33× on $N_{CE}$, at least 2.76× on $N_T$). Negative controls (`inputs/null_identical_regime.json` and `inputs/null_weak_alias_1p25x.json` with $\alpha \in [12.8, 15.36]$, $E_{\text{total}} \in [11.25, 13.75]$ nM) yield 0 of 4 false separations each.
- **Intracellular Efflux Regimes (`inputs/efflux_*.json`):** Parameterize fast clearance (0.4 to 0.6 $\text{min}^{-1}$, retention 0.05 to 0.10), intermediate efflux (0.05 to 0.10 $\text{min}^{-1}$, retention 0.20 to 0.35), and slow lipophilic depot (0.01 to 0.02 $\text{min}^{-1}$, retention 0.40 to 0.60) against Model A's intrinsic ternary ratchet.
- **Synthetic Cellular CSV Benchmarks (`inputs/cellular_curve_*.json`):** Model-anchored 8-point consistent curve ($\pm 0.05$ error) and 6-point discordant 40%-$D_{\max}$ curve ($\pm 0.05$ error) used strictly to verify static alias indistinguishability and falsification behavior.
- **SBML L3V2 Washout Chain (`inputs/mz1_brd4bd2_washout_chain.sbml.xml`):** Model A midpoint parameters converted to $\text{s}^{-1}$ (`km2` 0.0132, `h_bind` 0.01, `km3` 0.0053125, `km4_dT` 0.0043113636, `kcat_ret` 0.0013333333, `kcat_rel` 0.0003333333).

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
