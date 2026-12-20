# Figures: Label-Free Proteomics Imputation and Shared-Peptide Audit

Both dark-plate publication figures are rendered deterministically from the sanitized summary tables in `../results_sanitized/` using `lixfig.py` (`#060607` plate theme, `strict=True`, `audit == []`).

## Files

| Figure | Dimensions | Inputs (`../results_sanitized/`) | Panels |
| :--- | :---: | :--- | :--- |
| `proteomics-imputation-and-peptide-share-hero.{png,svg,json}` | `1600 x 900` | `imputation_100seeds_summary.csv`, `mnar_full_proteome_verified.json`, `peptide_group_share_summary.csv` | **Panel A:** HYE124 1:1 human false positives across MinDet, 100-seed Perseus, native NA-tolerant `limma`, complete-case `na.omit`, and Lixiviant full-proteome MNAR testing. **Panel B:** Sample A1 feasible share intervals vs. MaxQuant razor shares for 6 breaching targets plus the `STAT5A` 100x compatible control. |
| `proteomics-seed-flip-waterfall.{png,svg,json}` | `1600 x 1600` | `pathway_seed_barcode_r99.csv`, `imputation_100seeds_summary.csv`, `mnar_full_proteome_verified.json` | **Panel A:** 100-seed Perseus Reactome Release 99 barcode across all 7 ever-significant pathways (`0` of `7` invariant, `60` of `100` zero-hit seeds, Seed 3 mapping-invariant hits) alongside invariant 167-gene core BH `q`. **Panel B:** Protein-level seed instability (`505` unstable vs. `167` always-pass vs. `96` native NA-tolerant `limma`). **Panel C:** Pre-declared 5-marker MNAR evidence ratios (`SAA1` `141.71 >= 100`, `p <= 0.036`, zero imputed cells). |

## How to Re-Render

Set `LIXIVIANT_FONT_DIR` to a directory containing the static Inter (400, 500, 600) and Source Serif 4 (400) font files (font binaries are not committed to the public repository), then run:

```bash
python render_figures.py
```

The script writes deterministic PNG, path-outlined SVG, and JSON provenance manifests recording SHA-256 hashes of all inputs and outputs alongside `audit: []`.
