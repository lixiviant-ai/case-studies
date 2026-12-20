# Figures — Unaligned Quartet Splits

Both publication plates are rendered deterministically in the Lixiviant dark-plate theme (`lixfig.py`, `#060607` ground, validated CVD-safe palette, `strict=True` mechanical audit with `audit: []`) directly from the frozen sanitized tables in `../results/` and `../verifier_inputs/`.

## Re-render Locally

Install Matplotlib (`>= 3.10`) and point `LIXIVIANT_FONT_DIR` to a folder containing the static Inter (`400`, `500`, `600`) and Source Serif 4 (`400`) font files (font binaries are excluded from this repository):

```bash
LIXIVIANT_FONT_DIR=/path/to/fonts python figures/render_figures.py
```

Running `render_figures.py` exports deterministic `.png`, path-outlined `.svg`, and `.json` provenance manifests recording exact SHA-256 hashes of every output and input table.

## Plate-to-Table Provenance

### 1. `unaligned-quartet-splits-hero.png` (`1600 × 900`)
- **Panel A (Left) — YKR045C three-way aligner split:** Reads `../results/iqtree3_and_modern_aligners_baseline.csv` (columns `locus`, `aligner`, `requested_model`, `iqtree_split_index`, `ufboot`) for `YKR045C` (`Q3: Smik, Skud, Suva, Lklu`) across frozen ClustalW 2.1, frozen MUSCLE v5.3, and MAFFT v7.526 (`--auto`/`L-INS-i`) under IQ-TREE 3.1.4 `-m MFP`, `-m GTR+G`, `-m HKY+G`, and `-m JC` (`1,000` ultrafast bootstrap replicates).
- **Panel B (Right) — YGOB v7 quartet and locus flip rates:** Reads `../results/top24_flipped_quartets_iqtree3_muscle_vs_mafft.csv` (`m5_vs_mafft_flip_hky`, `m5_vs_mafft_flip_mfp`, `m5_vs_mafft_flip_jc`; `n = 24`), `../verifier_inputs/top_flipped_quartets_iqtree_audit.csv` (`both_jc_hky_flip`; `n = 24`), and `../verifier_inputs/ygob_150_loci_aligner_flip_screen.csv` (`scer_id`, `cw_vs_m5_flip`; `150` loci / `600` quartets).

### 2. `unaligned-quartet-splits-masking.png` (`1600 × 1600`)
- **Panel A (Top) — Exact quartet masking breakdown thresholds (`ρ*`):** Reads `../results/quartet_masking_bounds.csv` (`run_id`, `rho_star`, `rho_star_decimal`) across the five `threshold` rows comparing mammalian coding exon and yeast short-branch regimes under K80 and equal-input models.
- **Panel B (Bottom) — Gapped columns needed to overturn the leading split:** Reads `../results/phylo_sequence_audit.csv` (`run_id`, `gap_overturn_budget`, `gap_budget_tested`) paired with default IQ-TREE 3.1.4 `-m MFP` UFBoot support from `../results/iqtree3_and_modern_aligners_baseline.csv` for all five gap-sensitive gapped yeast alignments (`YER046W`, `YGL081W`, and `YKR045C`).
