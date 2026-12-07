# Multi-Omic Contradiction & Allosteric Regulation Audit (Yeast Proteomics + Metabolomics + Fluxomics)

Companion verification kit for the Lixiviant analysis at `https://lixiviant.ai/analyses/multiomic-allosteric-regulation/`.

## Quick Verification (< 1 second, Python 3 stdlib only)

```bash
python verify_yeast_multiomics.py
```

`verify_yeast_multiomics.py` requires **zero external packages** and independently verifies all four core findings from `tables/showcase_witnesses.json`:
1. **Forced non-passive allostery at 95% CI** on `Pdc1`, `Pfk1`/`Pfk2`, unflagged `Idh1`/`Idh2`, and `Cdc19` under forward irreversible Michaelis–Menten substrate kinetics without passive product-inhibition relief.
2. **Concrete 6-condition reversible Michaelis–Menten passive sufficiency witness for `Fum1`** (fumarase, flagged as regulated by `SIMMER`), verifying that every condition’s $(E^*, S^*, P^*, v^*)$ sits strictly inside Hackett et al.’s empirical `95% CI` measurement box across all six `C`/`N`/`P` chemostats.
3. **Same-culture 3-assay cross-modal contradictions at 95% CI** on Hackett et al.’s `Pdc1`, `Pfk1`/`Pfk2`, `Idh1`/`Idh2`, and `Cdc19`: verifies an explicit feasible $(\Delta e, \Delta s, \Delta v)$ triple for every 2-assay pair (`Proteomics + Metabolomics`, `Proteomics + Fluxomics`, `Metabolomics + Fluxomics`) inside Hackett et al.’s empirical dataset ceilings alongside the positive joint 3-assay passive shortfall.
4. **Calibrated ATP capacity staircase (`Possible` > `Adaptive` > `Committed`)** across Shen et al.’s `FY4` `D = 0.28 h⁻¹` (`C4`, `P4`, `N4`) calibrated `CDC19` and mitochondrial `ATPS_m` inventories (`54.94` > `40.92` > `30.29 mmol/gDW/h`).

## Full Raw-Source Baseline Recomputation

To fetch the pinned upstream repositories (`shackett/simmer@7138a45` and `yihuishen/metabolic_flux_regulation`) and recompute the point-estimate Michaelis–Menten $R^2$ baselines (`38/38` reactions), `95% CI` cross-modal shortfalls (`24/24` irreversible reactions), and calibrated Shen et al. enzyme inventories directly from the raw `.rda` / `.RData` files (asserting numerical agreement with `tables/*.csv`):

```bash
python fetch_public_inputs.py
python run_simmer_and_pairwise_baseline.py
```

## Contents

| Path | Description |
| --- | --- |
| `verify_yeast_multiomics.py` | Zero-dependency Python 3 verifier (`59` lines) checking all four quantitative claims at 95% CI |
| `run_simmer_and_pairwise_baseline.py` | Parses raw upstream `.rda`/`.RData` files, recomputes baselines, and asserts agreement with `tables/*.csv` |
| `fetch_public_inputs.py` | Downloads pinned upstream repositories (`shackett/simmer@7138a45` and `yihuishen/metabolic_flux_regulation`) |
| `DATA_PROVENANCE.md` | Full dataset provenance, unit conversions, and reversibility stratification |
| `tables/allosteric_38reactions_audit.csv` | Complete 38-reaction Hackett et al. (2016) passive-exclusion and effector screen summary |
| `tables/cross_modal_24irr_hackett_audit.csv` | All 24 evaluable irreversible Hackett et al. (2016) reactions comparing 2-assay vs. joint 3-assay consistency at 95% CI |
| `tables/calibrated_atp_capacity_ladder.csv` | 9-threshold Shen et al. (2024) ATP capacity staircase (`Possible`, `Adaptive`, `Committed`) |
| `tables/showcase_witnesses.json` | Numerical bounds, `Fum1` 6-condition reversible witness, and pairwise/3-way witnesses used by `verify_yeast_multiomics.py` |
| `figures/multiomic-allosteric-hero.png` | Figure 1: Passive-exclusion & single-effector screen across 38 yeast reactions |
| `figures/proteomics-to-metabolomics-handoff.png` | Figure 2: Same-culture 3-assay contradictions (Hackett 2016) & calibrated ATP capacity staircase (Shen 2024) |
