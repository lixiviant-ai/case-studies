# Quantitative systems biology case studies

Which features of a reaction-network model survive a proposed reduction?

- [Identical static hook curves, opposite washout durability—settled by pulsed degrader kinetics](protac-static-alias-pulsed-washout/): Anchored to published ITC/SPR constants for MZ1–BRD4BD2–VHL (Gadd et al. 2017; Roy et al. 2019), a cooperative slow-off degrader (α = 16–19.2, VHL = 9–11 nM) and its 8× reciprocal static alias (α = 2.0–2.4, VHL = 72–88 nM) produce mathematically identical steady-state hook curves across 0.01 nM to 100 µM (max |Δ| < 10⁻¹², Dmax = 94.8%, static Jacobian rank 1/5), and even a −4.5 nM VHL competitor titration leaves overlapping target-remaining bands. Pulsed washout separates them with zero overlap across the entire uncertainty box (0.0475–0.1384 vs. 0.0066–0.0196 catalytic events per loaded E3 ligase, ≥ 2.42× worst-case; 0.1229–0.3066 vs. 0.0171–0.0435 per pre-formed ternary complex, ≥ 2.82× worst-case), verified independently in under 2 seconds by a standalone SciPy ODE script. [Read the article](https://lixiviant.ai/analyses/protac-static-alias-pulsed-washout/).

[Workflow documentation](https://lixiviant.ai/docs/modules/systems-biology/)
