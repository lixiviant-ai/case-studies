# Figures

Deterministic Lixiviant dark-plate figures rendered strictly from `../summary_tables/*.csv` using `lixfig.py` (`lx.use("plate")`, `strict=True`, `audit == []`).

## Files

1. **`bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-hero.{png,svg,json}` (`1600×900`)**
   - **Panel A:** Ground-truth clone-pair accuracy across 24 HGSOC pairs (`p2`, `p3`, `p9`) for `PhyClone`, `CONIPHER`, `Pairtree`, and `Orchard` on ultra-deep targeted (`wgs_t`) and standard WGS (`wgs`), drawn from `../summary_tables/hgsoc_tool_concordance.csv` (columns: `sequencing_mode`, `ground_truth_relation`, `conipher_call`, `pairtree_call`, `orchard_call`, `phyclone_call`, `tools_disagree`).
   - **Panel B:** Live `phylo.tumor.clones` minimum separating CCF radii for linear (`X -> Y`) vs. branching (`X || Y`) relations across focal ties, multiplicity sensitivity, spatial positive controls, and the synthetic symmetric null, drawn from `../summary_tables/phylo_tumor_clones_summary.csv` (columns: `case_id`, `min_ccf_radius_x_to_y`, `min_ccf_radius_branching`).

2. **`bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-ccf-intervals.{png,svg,json}` (`1600×1600`)**
   - **Panel A:** Live `variant.analyze_tumor_cna` (`paired_ccf`) 95% Wilson paired CCF-change bounds across `p2` *GLIS3*, `p2` *ESRRG* (stationary vs. cross-region `m = 2 -> 1` switch), `SJBALL022611` single-locus `s0` (arm-level cnLOH vs. +BAF `(1,1)`), pooled 62-SNV `cl1` (genome-wide UPD vs. +BAF `(1,1)`), and synthetic steady diploid null, drawn from `../summary_tables/variant_tumor_cna_summary.csv` (`case_id`, `interval_or_verdict_summary`).
   - **Panel B:** Direct somatic VCF + CNA segment multiplicity-aliased SNV rates on `SJBALL022611 R1` (`n = 103`) and `HGSOC p2 ro1` (`n = 256`, focal+depth and pure top-depth of `5,060`), contrasting exact `cn_tolerance="0"` bars against default `cn_tolerance="0.1"` open diamonds, drawn from `../summary_tables/variant_tumor_cna_summary.csv`.

## Re-Rendering

Set `LIXIVIANT_FONT_DIR` to a folder containing the static Inter (400/500/600) and Source Serif 4 (400) fonts if not installed system-wide, then run:

```bash
python3 render.py
```
