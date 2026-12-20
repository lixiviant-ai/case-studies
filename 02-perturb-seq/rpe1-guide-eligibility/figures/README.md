# Dark-Plate Figures: Replogle RPE1 Guide Eligibility and NTC Calibration

Both figures are rendered deterministically on Lixiviant's `#060607` dark plate via `lixfig.py` (`strict=True`, `audit: []`) directly from the sanitized CSV tables in the parent folder.

## Figure 1: Guide Eligibility and 56-Batch Coverage (`rpe1-guide-eligibility.png`, 1600×900)

![Two-panel dark-plate chart of guide and batch eligibility across 167,119 cells, 985 targets, 120 genes, and 56 GEM groups in Replogle RPE1 Perturb-seq (Zenodo 12517650). Panel A uses horizontal bars of eligible targets out of 985 across four policies: single-guide filtering retains 0 of 985 targets (0 cells, 0 BH hits); paired-guide retention at n_min = 24 keeps 15 of 985 targets (970 dropped, 98.48%, 30 BH hits across 118,200 pairs); naive gene-prefix matching at n_min = 4 keeps 965 of 985 targets (dropping 20 HGNC-alias targets and 3,629 cells); and declared single-target pairs at n_min = 4 retain all 985 of 985 targets (167,119 cells, 1,762 BH and 414 FWER hits across 413 targets, a 58.7x discovery gain). Panel B plots SLC1A5 cells per GEM group (range 17 to 51; controls 119 to 260) against dashed cutoffs at 24 and 4 cells per arm: 50 qualifying batches appear as grey circles and 6 batches below 24 (GEM groups 4, 18, 23, 30, 45, and 48) appear as cream diamonds, with a callout to GEM 18 at 23 cells (one short of 24; all 56 qualify at n_min = 4).](rpe1-guide-eligibility.png)

- **Panel A data:** [screen_policy_summary.csv](../screen_policy_summary.csv) (`targets_ge1_batch`, `targets_zero_batches`, `bh_fdr05_rejects`), [screen_target_eligibility_985.csv](../screen_target_eligibility_985.csv) (985 rows), and [hgnc_alias_20_targets.csv](../hgnc_alias_20_targets.csv) (20 targets, 3,629 cells).
- **Panel B data:** [batch_coverage_56.csv](../batch_coverage_56.csv) (`gem_group`, `SLC1A5`, `controls`, `minimum_24`, `minimum_4`).
- **Exports:** [rpe1-guide-eligibility.png](rpe1-guide-eligibility.png), [rpe1-guide-eligibility.svg](rpe1-guide-eligibility.svg), [rpe1-guide-eligibility.json](rpe1-guide-eligibility.json).

## Figure 2: 3,840-Contrast NTC Null Calibration (`rpe1-guide-eligibility-square.png`, 1600×1600)

![Two-panel square dark-plate chart of leave-one-out non-targeting control calibration across 32 constructs and 120 genes (3,840 null contrasts) in Replogle RPE1 Perturb-seq (Zenodo 12517650). Panel A compares empirical false-positive rates at p < 0.01 against the 1.00% nominal dashed line using horizontal bars (solid for X spliced counts, hatched for layers/matrix total counts): Lixiviant covariate_crt holds 1.07% on X (5.49% at p < 0.05) and 1.43% on matrix (5.47% at p < 0.05); PyDESeq2 0.7.0 GEM-group pseudobulk holds 0.81% on X (4.06% at p < 0.05, 0 BH false positives, requiring at least 2 batches); default pooled Scanpy 1.13.1 Wilcoxon inflates tail false positives to 2.21% on X (6.95% at p < 0.05, 7 BH false positives) and 2.55% on matrix (7.63% at p < 0.05, 9 BH false positives). Panel B shows genomic inflation factor (lambda_GC) relative to the 1.00 ideal dashed line using method-shaped lollipops: Lixiviant covariate_crt sits near unity at 0.985 on X (cream circle) and 1.041 on matrix (grey square); PyDESeq2 0.7.0 is conservative at 0.900 (blue triangle); Scanpy 1.13.1 Wilcoxon is inflated at 1.054 on X (filled coral diamond) and 1.149 on matrix (open coral diamond).](rpe1-guide-eligibility-square.png)

- **Panels A and B data:** [ntc_calibration_comparison.csv](../ntc_calibration_comparison.csv) (`method`, `layer`, `lambda_gc`, `fpr_at_0_05`, `fpr_at_0_01`, `bh_fdr05_false_positives`).
- **Exports:** [rpe1-guide-eligibility-square.png](rpe1-guide-eligibility-square.png), [rpe1-guide-eligibility-square.svg](rpe1-guide-eligibility-square.svg), [rpe1-guide-eligibility-square.json](rpe1-guide-eligibility-square.json).

## Regenerate Locally

Set `LIXIVIANT_FONT_DIR` to a folder containing static Inter (400, 500, 600) and Source Serif 4 (400) font files and run from the companion root:

```bash
python figures/render.py
```
