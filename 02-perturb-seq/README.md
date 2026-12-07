# Perturb-Seq case studies

How many cells remain eligible when the guide assignment rule changes?

- [Why a single-guide filter drops all 16,815 cells in a Replogle RPE1 Perturb-seq comparison](rpe1-guide-eligibility/): Independent Python and Lixiviant Screen both retained 16,815 cells with paired guides included and zero with single guides required, across the selected controls and two targets in Zenodo 12517650. [Read the article](https://lixiviant.ai/analyses/rpe1-guide-eligibility/).
- [Zero-training combinatorial CRISPR epistasis without a neural virtual cell](combinatorial-crispr-epistasis-without-training/): On Norman et al. (*Science* 2019, 111,445 K562 cells across 111 matched double-gene perturbations), additive and log-additive single-gene baselines misclassify progenitor-pool saturation as epistasis and show near-zero correlation with Norman's orthogonal pooled-growth e-map. Zero-training stationary Markov composition separates finite-sample composition saturation from genuine genetic interactions, jumping to Spearman ρ = +0.354 (p = 2.4 × 10⁻⁴) against the orthogonal growth e-map and verifying exact per-state residuals across all 12 biological states. [Read the article](https://lixiviant.ai/analyses/combinatorial-crispr-epistasis-without-training/).

[Workflow documentation](https://lixiviant.ai/docs/modules/perturb-seq/)
