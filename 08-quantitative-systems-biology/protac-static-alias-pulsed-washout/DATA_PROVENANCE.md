# Data Provenance & Parameter Derivation

All biophysical parameter ranges in `inputs/pulsed_washout_request.json` are anchored to open peer-reviewed literature on the VHL-recruiting BET degrader MZ1 targeting BRD4BD2. Consistent physical units are used throughout: concentrations in **nM**, time in **min**, bimolecular association rates in **nM⁻¹ min⁻¹**, and first-order dissociation/turnover rates in **min⁻¹**.

## Primary Literature Sources

1. **Gadd, M. S., Testa, A., Lucas, X., Chan, K.-H., Chen, W., Lamont, D. J., Zengerle, M., & Ciulli, A. (2017).** *Structural basis of PROTAC cooperative recognition for selective protein degradation.* Nature Chemical Biology, 13, 514–521. DOI: `10.1038/nchembio.2329` (PDB: 5T35).
   - Binary ITC affinity of MZ1 for BRD4BD2: $K_P = 15 \pm 1$ nM $\rightarrow$ box `[14, 16]` nM.
   - Binary ITC affinity of MZ1 for VCB (VHL–Elongin C–Elongin B): $K_E = 66 \pm 6$ nM $\rightarrow$ box `[60, 72]` nM.
   - Positive ternary cooperativity for VCB:MZ1:BRD4BD2: $\alpha = 17.6$ $\rightarrow$ Model A box `[16, 19.2]` ($\pm 9.1\%$).
   - Weakly cooperative bromodomain comparison ($\alpha \approx 2.3$ for BRD4BD1/BRD2BD2) $\rightarrow$ Model B exact 8× reciprocal alias $\alpha' = \alpha / 8 \in [2.0, 2.4]$ (midpoint 2.2).

2. **Roy, M. J., Winkler, S., Hughes, S. J., Whitworth, C., Galant, M., Farnaby, W., Rumpel, K., & Ciulli, A. (2019).** *SPR-Measured Dissociation Kinetics of PROTAC Ternary Complexes Influence Target Degradation Rate.* ACS Chemical Biology, 14(3), 361–368. DOI: `10.1021/acschembio.9b00092` (PMC6423499, CC BY).
   - SPR dissociative half-life of VCB:MZ1:BRD4BD2 ternary complex: $t_{1/2} \approx 130$ s ($k_{\text{off}} \approx 0.32\text{ min}^{-1}$).
   - With $k_3 \in [0.08, 0.09]\text{ nM}^{-1}\text{min}^{-1}$, detailed balance $k_{-3} = k_3 K_E / \alpha$ yields `[0.250, 0.405] min⁻¹` ($t_{1/2} \in [102.7, 166.4]$ s, midpoint 130.5 s) for Model A and `[2.000, 3.240] min⁻¹` ($t_{1/2} \in [12.8, 20.8]$ s, midpoint 16.3 s) for Model B.

3. **Riching, K. M., Mahan, S., Corona, C. R., McDougall, M., Vasta, J. D., Robers, M. B., Urh, M., & Daniels, D. L. (2018).** *Quantitative Live-Cell Kinetic Degradation and Mechanistic Profiling of PROTAC Mode of Action.* ACS Chemical Biology, 13(9), 2758–2770. DOI: `10.1021/acschembio.8b00465`.
   - Live-cell HiBiT-BRD4 kinetic degradation benchmarks ($D_{\max} \approx 90\text{–}96\%$, optimal degradation in the tens-of-nanomolar window, durable depletion for MZ1 vs. rapid rebound for weaker/faster-off degraders).

4. **Ottis, P., Palladino, C., Thienger, P., Britschgi, A., Heichinger, C., Berrera, M., et al. (2019).** *Cellular Resistance Mechanisms to Targeted Protein Degradation Converge Toward Impairment of the Engaged Ubiquitin Transfer Pathway.* ACS Chemical Biology, 14(10), 2215–2223. DOI: `10.1021/acschembio.9b00525`.
   - Documents wide cellular variation in active E3 ubiquitin ligase levels across tumor lineages, motivating the 8× reciprocal $E_{\text{total}}$ comparison (`[9, 11]` nM in Model A vs. `[72, 88]` nM in Model B).

5. **Bartlett, D. W., & Gilbert, A. M. (2021).** *A kinetic proofreading model for bispecific protein degraders.* Journal of Pharmacokinetics and Pharmacodynamics, 48, 149–163; and **Bartlett, D. W., & Gilbert, A. M. (2022).** *Translational PK-PD for targeted protein degradation.* Chemical Society Reviews, 51, 3477–3486.
   - Guides basal target turnover ($k_{\text{deg}} \in [0.0028, 0.0032]\text{ min}^{-1}$, $t_{1/2} \approx 3.85$ h; $k_{\text{syn}} \in [0.0056, 0.0064]\text{ nM min}^{-1}$, baseline $P_0 \approx 2.0$ nM so ligase remains in 5×–40× excess) and ternary catalytic degradation rate ($k_{\text{cat}} \in [0.09, 0.11]\text{ min}^{-1}$).

## Protocol & Sensitivity Control

- **Pulse & Washout Protocol:** `pulse_dose = 30` nM (aligned to hook optimum $d^* = \sqrt{K_P K_E} \approx 31.5$ nM), `washout_target = 2` nM (baseline target level), `sigma = 1` (neutral binary shielding required by the rapid-equilibrium static family), and post-catalytic drug-on-ligase retention `f` in `[0.75, 0.85]` (held identical across both models).
- **Zero-Retention Sensitivity Control ($f = 0$):** Re-running `qsp.degrader-pharmacology.v1` with `f = "0"` in both models preserves strict separation on both `frozen_target_washout` (`[0.0452, 0.1277]` vs. `[0.0066, 0.0194]`, gap 0.0258) and `frozen_target_ternary_washout` (`[0.1185, 0.2766]` vs. `[0.0170, 0.0429]`, gap 0.0757).
