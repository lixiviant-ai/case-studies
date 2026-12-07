# Identical static hook curves, opposite washout durability—settled by pulsed degrader kinetics

Companion code, public inputs, sanitized outputs, and standalone verification script for the Lixiviant Systems Biology analysis:
[https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/](https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/)

## What this benchmark demonstrates

Under rapid-equilibrium four-edge binding with neutral binary shielding ($\sigma = 1$) and E3 ligase in excess, ternary cooperativity ($\alpha$) and active E3 ligase concentration ($E_{\text{total}}$) enter the steady-state PROTAC hook curve solely through their product $\alpha E_{\text{total}}$. Anchored to published ITC and SPR constants for the BET degrader MZ1 targeting BRD4BD2 via VHL (Gadd et al., *Nat. Chem. Biol.* 2017; Roy et al., *ACS Chem. Biol.* 2019), this companion repository compares:

- **Model A (MZ1–BRD4BD2 cooperative regime):** $\alpha \in [16, 19.2]$, $E_{\text{total}} \in [9, 11]$ nM, ternary dissociation half-life $t_{1/2} \approx 130.5$ s.
- **Model B (8× static alias):** $\alpha \in [2.0, 2.4]$, $E_{\text{total}} \in [72, 88]$ nM, ternary dissociation half-life $t_{1/2} \approx 16.3$ s, with all other kinetic and binding parameters held identical.

Across 0.01 nM to 100 µM, paired realizations produce mathematically identical steady-state hook curves ($\max |\Delta| < 10^{-12}$, $D_{\max} = 94.83\%$, $d^* = 31.46$ nM, static Jacobian rank 1/5). Across realistic parameter uncertainty boxes, even a calibrated −4.5 nM VHL-competitor titration leaves overlapping target-remaining bands (3.9%–12.7% vs. 3.2%–8.8%). By contrast, Lixiviant's `qsp.degrader-pharmacology.v1` workflow identifies pulsed washout (`frozen_target_washout`) as a strictly disjoint discriminating probe: 0.0475–0.1384 vs. 0.0066–0.0196 catalytic events per drug-loaded E3 ligase (gap 0.0279, worst-case ratio $\ge 2.42\times$, midpoint ratio 7.2×) and 0.1229–0.3066 vs. 0.0171–0.0435 per pre-formed ternary complex (gap 0.0794, worst-case ratio $\ge 2.82\times$).

## Quick 2-second independent verification (no API key required)

```bash
pip install numpy scipy
python verify_protac_static_alias.py
```

`verify_protac_static_alias.py` reads `inputs/pulsed_washout_request.json` and `results/probe_discrimination.csv`, independently verifies static hook equivalence across 500 concentrations × 100 paired draws ($\max |\Delta| < 10^{-12}$), and integrates the post-washout mass-action ODEs via `scipy.integrate.solve_ivp` across 200 stratified draws (including extreme kinetic corners), confirming 0/200 overlap and strict enclosure inside the bounded intervals.

To reproduce the conventional static hook curve, 4PL fit, and static Fisher Jacobian rank check:

```bash
python run_static_hook_baseline.py
```

## Directory layout

- `inputs/pulsed_washout_request.json` — Exact request payload submitted to `qsp.degrader-pharmacology.v1` (`mode: "open_and_pulsed_washout"`).
- `results/probe_discrimination.csv` — Sanitized bounded prediction intervals, ordering, separation margins, and units across all four candidate experimental probes.
- `results/static_hook_curve.csv` — Midpoint and box-envelope steady-state hook curves (0.01 nM to 100 µM).
- `results/washout_trajectories.csv` — SciPy `solve_ivp` cumulative post-washout catalytic event curves (0–15 min) for midpoint and 200 box draws.
- `results/baseline_summary.json` — Summary metrics from the static hook baseline and Fisher Jacobian SVD.
- `verify_protac_static_alias.py` — Standalone 2-second NumPy/SciPy verifier.
- `run_static_hook_baseline.py` — Conventional 4PL / static hook baseline and Jacobian rank check.
- `render_hero.py` — Script used to generate `figures/protac-static-alias-hero.png`.
- `DATA_PROVENANCE.md` — Literature citations, parameter derivations, and unit conventions.

## Scope

This repository is strictly for **mechanistic research and experimental assay design**, not clinical dosing, PK/PD translation, or patient regimen selection.

## Documentation

- [Degrader Pharmacology Workflow](https://lixiviant.ai/docs/modules/systems-biology/degrader-pharmacology/)
- [Systems Biology Module](https://lixiviant.ai/docs/modules/systems-biology/)
- [Lixiviant API Quickstart](https://lixiviant.ai/docs/quickstart/)
