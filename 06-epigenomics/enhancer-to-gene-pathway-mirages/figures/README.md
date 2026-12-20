# Publication Figures — Enhancer-to-Gene Pathway Mirages (K562 ENCODE-rE2G)

Both dark-plate figures are rendered deterministically from `../results_sanitized/*.csv` using `render_figures.py` and the self-contained `lixfig.py` theme module (`lx.use("plate", strict_fonts=True)`, `strict=True`, `lx.audit(fig) == []`).

## Figure Inventory

1. **`e2g-pathway-audit-hero.png` / `.svg` / `.json`** (`1600×900`, wide 2-panel hero)
   - **Panel A (Reactome R99 ORA vs. CRISPRi):** Plots `−log10` BH-adjusted `q`-values from `../results_sanitized/pathway_e2g_comparison_summary.csv` (`nearest_tss_ora655_r99_q`, `top1_abc_ora655_r99_q`, `abc_ge_0_02_ora655_r99_q`, `crispri_ora655_r99_q`) across all 9 Reactome Release 99 pathways (out of 655 tested) crossing 5% BH FDR under any mapping rule.
   - **Panel B (R99 audit range: pre-audit vs. K = 58):** Plots `−log10` pre-perturbation and post-`K = 58` hypergeometric `p`-value ranges (`nom_r99_pre_p_best`, `nom_r99_pre_p_worst`, `nom_r99_post_k58_p_best`, `nom_r99_post_k58_p_worst`, `nom_r99_post_k58_diag12_worst_bh_q`) across the 3 true K562 pathways, 4 headline false positives including *Signal Transduction* (`R-HSA-162582`), and negative control *DNA Repair* (`R-HSA-73894`).

2. **`e2g-enhancer-skipping-locus.png` / `.svg` / `.json`** (`1600×1600`, square 2-panel mechanistic & controls plate)
   - **Panel A (Nested β-globin LCR HS2 elements):** Diagrams the five CRISPRi-validated globin targets (`HBE1`, `HBG2`, `HBG1`, `HBD`, `HBB`) from `../results_sanitized/enhancer_skipping_ledger.csv` (`chr11:5280370-5281170`, `chr11:5280486-5280986`), contrasting links kept vs. dropped by Nearest-TSS, Top-1 ABC, and default multi-target `ABC >= 0.02`.
   - **Panel B (Bystander removal & unsplit controls):** Plots paired `−log10` Reactome R99 BH `q` shifts from `../results_sanitized/pathway_e2g_comparison_summary.csv` (`nearest_tss_ora655_r99_q` -> `active_only_nearest_r99_q`; `abc_ge_0_02_ora655_r99_q` -> `active_only_abc_ge_0_02_r99_q`) alongside the unsplit 119-active CRISPRi bundle positive control (`crispri_ora655_r99_q`) and negative controls (`R-HSA-73894` DNA Repair, `q = 1.000`; random 214-enhancer draw `0/655`).

## Re-Rendering

Set `LIXIVIANT_FONT_DIR` to a local folder containing static Inter (400/500/600) and Source Serif 4 (400) fonts and run:

```bash
PYTHONDONTWRITEBYTECODE=1 python render_figures.py
```
