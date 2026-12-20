# Agent Navigation & Verification Contract

This folder is the sanitized public companion package for:
`https://lixiviant.ai/analyses/fgsea-gseapy-topgo-bh-fdr-audit/`

## Fast Verification Command

Run this first to verify every reported count, exact unweighted KS enrichment score, shared-seed correlation, and `topGO` child-elimination contingency shift directly from the frozen inputs:

```bash
python 04_verify_gsea_topgo_claims.py
```

Expected exit code: `0`, ending with `ALL CHECKS PASSED`.

## Public Lixiviant Workflows Covered

1. `functional.gsea-certified.v2` — Deterministic preranked GSEA across a declared ranked gene list and pathway library with exact BH and arbitrary-dependence BY false discovery control plus tie-order robustness auditing (`https://lixiviant.ai/docs/modules/functional/gsea-certified/`).
2. `functional.rotation-pathways.v1` — Covariate-adjusted sample-level pathway rotation testing directly on expression matrices and linear design contrasts (`https://lixiviant.ai/docs/modules/functional/rotation-pathways/`).
3. `functional.ora_conditional_dag.launch_v2` — Conditional Gene Ontology DAG enrichment across a declared background, query gene list, term memberships, and child-to-parent edges with valid family-level 5% false discovery control (`https://lixiviant.ai/docs/modules/functional/ora-conditional-dag/`).

## Scope Boundaries

- Primary GSEA parity comparisons hold the statistic fixed (`weight = 0` / `gseaParam = 0`) across `fgsea`, `GSEApy`, and `functional.gsea-certified.v2` on the identical 13,837-gene 1-to-1 airway ranking and 176 MSigDB `2026.2.Hs` `C2:CP:PID` sets. Default weighted (`weight = 1` / `gseaParam = 1`) 50-seed sweeps are reproduced by `02_run_fgsea_seed_sweep.R` and `02_run_gsea_seed_sweep.py --weight 1.0`.
- `topGO` comparisons hold the background (`12,326` GO:CC-annotated genes), DEG query (`3,583` genes at `padj < 0.05`), and term universe (`661` `GO:CC` terms of size 10–200; `493` child-to-parent edges) identical across `classic`, `elim`, `weight01`, and `functional.ora_conditional_dag.launch_v2`.
- All inputs and results are strictly public and openly licensed (CC BY 4.0 / Artistic-2.0). Do not infer undocumented API parameters or internal implementation details from this folder.
