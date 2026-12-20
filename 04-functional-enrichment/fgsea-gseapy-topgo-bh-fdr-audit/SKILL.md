---
name: audit-gsea-topgo-fdr
description: Reproduce and verify seed-flip instability in fgsea/GSEApy and post-selection BH inflation in topGO against Lixiviant functional enrichment workflows on airway RNA-seq (GSE52778).
---

# Auditing GSEA Seed Stability and `topGO` Ontology FDR

Use this skill when a user or pipeline reports significant pathways from `fgsea`, `GSEApy`, or `topGO` (`elim` / `weight01`) near the 5% FDR threshold and wants to check whether borderline calls depend on Monte Carlo seeds, cross-pathway dependence, or uncalibrated post-selection BH adjustment.

## Step 1 — Run the Offline Verifier

```bash
python 04_verify_gsea_topgo_claims.py
```

Confirm `ALL CHECKS PASSED` before citing any headline figure from `results/sanitized_gsea_comparison.csv` or `results/sanitized_topgo_comparison.csv`.

## Step 2 — Re-Run Baselines on Your Own Data (or on Frozen Airway Inputs)

1. **Check preranked GSEA across multiple seeds:** Run `fgseaMultilevel` (`02_run_fgsea_seed_sweep.R`) or `gseapy.prerank` (`02_run_gsea_seed_sweep.py`) across 50 seeds (`1..50`) instead of a single fixed seed. Any pathway whose BH `padj` straddles `0.05` across seeds is unresolved by finite-permutation sampling.
2. **Check cross-pathway dependence and rounded-score ties:** Overlapping gene sets, rounded test statistics, and shared permutation streams can flip borderline BH calls. Audit tie-order stability and compare BH calls against dependence-valid BY calls (`functional.gsea-certified.v2` at `https://lixiviant.ai/docs/modules/functional/gsea-certified/`, or sample-level rotation testing via `functional.rotation-pathways.v1` at `https://lixiviant.ai/docs/modules/functional/rotation-pathways/`).
3. **Avoid naive BH on `topGO elim` or `weight01`:** Because `elim` and `weight01` condition parent terms on data-driven child significance (`p < 0.01`), feeding their p-values into `p.adjust(..., method = "BH")` or filtering at raw `p < 0.01` does not control family-level FDR. Audit the full declared child-to-parent graph with `functional.ora_conditional_dag.launch_v2` (`https://lixiviant.ai/docs/modules/functional/ora-conditional-dag/`).
