# Publication Figures (`enrichment-background-same-hits`)

Both dark-plate figures are rendered deterministically from `../results/*.csv` with `render_figures.py` and the bundled `lixfig.py` theme module (zero hardcoded data literals, symmetric 72 px canvas margins, `audit == []`, path-outlined SVG exports, and SHA-256 input manifests).

## Re-running Locally

Install Matplotlib 3.10+ (plus Inter and Source Serif 4 fonts pointed to by `LIXIVIANT_FONT_DIR`) and run:

```sh
python -B render_figures.py
```

## Panel-to-Table Data Traceability

### 1. `enrichment-background.png` (1600x900, Hero)
- **Panel A (Left):** Same 32 of 74 projected hits in R-HSA-2219528 (PI3K/AKT Signaling in Cancer) across four setups, read from `../results/r_baseline_comparison.csv` (`method`, `focal_gene_ratio`, `focal_bg_ratio`, `terms_tested`, `focal_bh_padj`, `sig_bh_05`).
- **Panel B (Right):** Exhaustive 64-pattern partition of all 1,564 Reactome 98 pathways (152 ever-passing plotted, 1,412 never-passing disclosed in footnote), read from `../results/decision_ledger.csv` (`main_class`) and `../results/workflow_verification_summary.csv` (`curation_R-HSA-2219528`, `curation_R-HSA-114604`).

### 2. `enrichment-abundance.png` (1600x1600, Square)
- **Panel A (Top Left):** Pooled-CPM quartile selection share on 13,837 one-to-one genes, read from `../results/strata_rates.csv` (`background == "strict"`, `bands == 4`).
- **Panel B (Top Right):** Total passing pathways across 1, 2, 4, and 8 bands on full (13,837) and covered (7,617) one-to-one universes, read from `../results/strata_counts.csv` and `../results/strata_terms.csv` (computing the 66-ID overlap between 2- and 4-band covered 67-call runs).
- **Panel C (Middle):** ID-level uniform (143) vs. 4-band (69) decision decomposition and 59-pathway overlap with one-to-one background losses (64), read from `../results/strata_terms.csv`.
- **Panel D (Bottom):** Four focal pathway BH-adjusted trajectories across 1, 2, 4, and 8 bands on aligned dual log scales (boundary pathways top, stable example R-HSA-1474244 bottom), read from `../results/strata_terms.csv` and `../results/shortlist_58.csv`.

## Accessible Alt-Text

### `enrichment-background.png`
Two-panel dark-plate chart of Reactome 98 over-representation calls on GSE52778 human airway smooth muscle DEGs (1,564 pathways, 5% BH cutoff). Panel A compares the same 32 of 74 hits in PI3K/AKT Signaling in Cancer (R-HSA-2219528) across four setups: full candidate background (N = 14,001, M = 1,564, expected 20.14 hits, BH 0.0279, 152 calls, cream circle), clusterProfiler 4.22.1 opt-in enrichment_force_universe = TRUE (N = 14,001, M = 1,552, BH 0.0277, 154 calls, teal diamond), clusterProfiler 4.22.1 default (N = 7,642, M = 1,552, expected 22.13 hits, BH 0.1163, 82 calls, coral square), and pathway-covered background (N = 7,642, M = 1,564, expected 22.13 hits, BH 0.1172, 82 calls, blue triangle) relative to a vertical dashed 5% BH cutoff. Panel B partitions the 152 pathways passing in at least one of 64 exhaustive mapping patterns (representing 3,145,728 legal single-symbol assignments): 79 pass both backgrounds always, 63 pass full-only always (including PI3K/AKT, curation cost 0), 7 depend on mapping in the full background only (including GPVI, curation cost 2), and 3 depend on mapping in the covered background only, with 1,412 pathways missing both backgrounds in all 64 patterns.

### `enrichment-abundance.png`
Four-panel dark-plate chart of abundance-stratified enrichment sensitivity on the 13,837 one-to-one GSE52778 genes (3,790 selected, 1,564 Reactome 98 pathways, 5% BH cutoff). Panel A shows selection share rising monotonically across pooled-CPM abundance quartiles: 15.7% (Q1), 24.6% (Q2), 30.0% (Q3), and 39.3% (Q4). Panel B compares total passing calls across 1, 2, 4, and 8 abundance bands: full one-to-one (13,837 genes, cream solid circles) drops from 143 to 75, 69, and 67, while pathway-covered one-to-one (7,617 genes, blue dashed triangles) drops from 79 to 67, 67, and 60, with the two 67-call runs sharing 66 pathway IDs. Panel C decomposes the uniform (143) versus 4-band (69) full one-to-one calls by pathway ID: 75 uniform-only calls lost (59 overlapping the 64 calls lost under the covered background), 68 retained, 1 gained (TNFs bind their physiological receptors, R-HSA-5669034), and 1,420 missing both (76 changed calls). Panel D traces four focal pathways across 1, 2, 4, and 8 bands on aligned log scales against the 5% BH cutoff: PI3K/AKT (R-HSA-2219528, cream circles) rises from 0.0301 to 0.1656 at 4 bands, Signaling by VEGF (R-HSA-194138, coral squares) rises from 0.00357 through 0.0479 at 2 bands to 0.13683 at 4 bands, TNFs bind receptors (R-HSA-5669034, teal diamonds) moves the opposite direction from 0.05380 to 0.03468, and the stable example Extracellular matrix organization (R-HSA-1474244, blue triangles in the lower aligned scale) remains below 10^-4 across all 136 settings alongside 58 exploratory shortlist pathways.
