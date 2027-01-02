---
name: bulk-rna-expression-or-cell-composition
description: Separate within-population expression shifts from cell-type RNA composition changes in bulk RNA-seq using offline linear sensitivity bounds, paired-change checks, reference compatibility diagnostics, and signature-aware bulk count auditing.
---

# Bulk RNA Expression vs. Cell Composition Skill

- **Canonical analysis:** https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/
- **Hosted count workflow:** https://lixiviant.ai/docs/modules/expression/audit-bulk/ (`expression.audit.bulk` v1, 10 credits hosted; https://lixiviant.ai/docs/quotes/, https://lixiviant.ai/docs/mcp/)
- **Related live analyses:** https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/ · https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/ · https://lixiviant.ai/analyses/airway-paired-donors/

## When to use this skill

Use this skill whenever a bulk RNA-seq marker rises (or falls) and a collaborator asks whether expression changed inside a target cell population or whether cell composition shifted instead. Keep three estimands distinct throughout: whole-sample bulk abundance, within-population relative RNA abundance, and transcript copies per physical cell.

## Step-by-step triage protocol

1. **Test two-population share and reading bounds offline (`boundary.py`):** Supply matched linear-scale bulk readings (`Y0`, `Y1`), plausible starting and final target RNA shares (`w0`, `w1` in (0, 1]), and fixed background `B`. Direction resolves a decrease strictly when w1/w0 > R = (Y1 - B)/(Y0 - B). In the fixed-background TIL10 worked example (55.6149 to 122.4935, B = 1.9925, R = 2.2472), equality sits at w_* = 22.47213157% (~22.47%), symmetric share error must stay strictly below e_crit ≈ 2.3183 pp per share, and ±2 pp share bounds stay resolved at ±1% bulk reading error (0.5517–0.9832) before turning unresolved at ±2% (0.5405–1.0035; cutoff d ≈ 1.8306%).
2. **Test justified paired-change bounds (`paired_change.py`):** If shared assay calibration supports bounding the gain Δ = w1 - w0 more tightly than marginal shares alone, pass `--change lo,hi`. On the TIL10 7–13% versus 27–33% box (unresolved at 0.4780–1.0816), any guaranteed gain strictly above 16.2138 pp (such as 17–23 pp; worst corner 13% to 30% gives 0.9739×) rules out every within-CD8 increase.
3. **Check cell-fraction RNA yield and secondary marker sources:** Convert physical cell fraction f to RNA share via w = f * r / (1 - f + f * r); at f = 0.20 in TIL10, moving yield ratio r from 1.0 to 1.2 flips +12.31% to -2.61% (crossover r ≈ 1.1594). Check whether an omitted population such as natural killer (NK) cells expresses the marker (e.g., post-hoc case `925L-10-10-75`, where omitting 10% NK implied +6.20% vs. -25% imposed, break-even ~1.99% NK, while all 4 of 4 multi-gene fits inferred a decrease).
4. **Audit reference compatibility before trusting deconvolved shares:** Exclude the tested marker and its co-expressed subunits (`CD8A` and `CD8B`) from share fitting, and check padded non-target reference envelopes [max(0, min - k * max), min(10^6, (1 + k) * max)] at k = 0, 0.10, 0.25 (`check_reference.py`, `compatible_control.py`, `robustness.py`). Remember that least-squares point fits still return numbers when every panel fails compatibility (all 24 distinct `GSE107011` panels failed at k = 0.25, and 18 of 24 required relaxing 3–9 markers).
5. **Audit supported bulk counts with a declared signature (`expression.audit.bulk`):** Never round TPMs into count models. Run R DESeq2 (`replay_counts.R`) for whole-sample testing and pair it with [`expression.audit.bulk`](https://lixiviant.ai/docs/modules/expression/audit-bulk/) on supported bulk count inputs, aligned metadata, and a declared signature matrix to check whether called bulk DEGs (adjusted p < 0.05) remain compatible with a composition explanation (`results/audit_bulk_per_gene.csv` and `results/audit_bulk_summary.csv`).
6. **Check regression design before adjusting for estimated shares:** Dropping one share with an intercept removes exact sum-to-1 dependence, yet treatment group can still be collinear with remaining shares; check rank, group overlap, and estimation uncertainty. A common additive fraction covariate does not identify a population-specific treatment effect; use matched population-resolved measurements or a cell-type-aware model such as CARseq plus a marker-exclusion check.

## Offline verification commands

```sh
python -B verify.py
python -B verify_bulk_expression_composition.py
python -B boundary.py
python -B paired_change.py
python -B test_controls.py
```
