# Publication Figures (`paired-pathway-ranked-list`)

Both dark-plate figures are rendered deterministically from `../data/` and `../results/` by `../render_figures.py` using the bundled `lixfig.py` theme module (zero hardcoded data literals, symmetric 72 px canvas margins, `audit == []`, path-outlined SVG exports, and SHA-256 input manifests).

## Re-running Locally

Install Matplotlib 3.10+, set `LIXIVIANT_FONT_DIR` to a local folder holding static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run from the companion root:

```sh
python -B render_figures.py
```

## Panel-to-Table Data Traceability

### 1. `paired-pathway-donors-hero.png` (1600x900, Hero)

- **Panel A (Left):** Base signed 8-donor profiles A, B, and A + B recovered from scaled rows `A10..A17` and `B10..B17` in `../data/original_overlap.tsv` and `../data/original_apart.tsv`, contrasting 6 of 8 positive donor totals (two shared decreases in S7 and S8) against 8 of 8 positive donor totals (no shared decreases) at fixed pathway total 17.
- **Panel B (Right):** Exact raw two-sided paired-sum p-values across all 56 B-decrease placements (`../results/placements.csv`: 6 placements at 2 shared -> 24/256 = 0.09375; 30 at 1 shared -> 16/256 = 0.0625; 20 at 0 shared -> 2/256 = 0.0078125; 12-fold raw p-ratio; labeled "Sum test · unadjusted p = 0.05" reference line), with shared GSEApy 1.3.2 `prerank` TARGET ES (0.595238) and pinned NES (1.883126) read from `../results/gseapy.csv`.
- **Caption:** Two synthetic eight-donor tables share gene totals (A = 10, B = 7) and pathway sum (17) yet differ 12-fold in raw paired-sum p-values across 56 placements (24/256 versus 2/256; 256 flips, ties included). GSEApy 1.3.2 receives the same RNK (walk 25/42, ES 0.595238, pinned NES 1.883126, default 1.868028).

### 2. `paired-pathway-rerank-square.png` (1600x1600, Square)

- **Panel A (Top):** Exact weighted running enrichment score curves (weight 1, 9-decimal paired t-statistics) across gene ranks 1 to 100 computed directly from `../data/distinct_overlap.tsv`, `../data/distinct_apart.tsv`, and `../data/distinct.gmt` (`TARGET` 16 rows, 84 background rows). The shared observed curve (peak 13/14 = 0.928571 at rank 22, 16/16 targets) splits after reversing donor S8 across all 100 rows into 20/21 (0.952381, rank 20, 16/16 targets) versus 0.844770 (rank 10, 8/16 targets G00 to G07).
- **Panel B (Bottom):** Full 256-assignment global-sharp-null `|ES| >= 13/14` tail summary read directly from `../results/es_by_sign.csv` (`overlap_ES_fraction`, `apart_ES_fraction`, `overlap_tail`, `apart_tail`) and `../results/gseapy.csv` (shared NES 2.390620), with labeled "Reranked ES test · unadjusted p = 0.05" reference line (at 0.05 × 256 = 12.8). Totals are 14/256 = 0.0546875 (12 greater + 2 equal) versus 12/256 = 0.046875 (10 greater + 2 equal), decomposed into 4 both, 10 first-only, 8 second-only, and 234 neither.
- **Caption:** Both 16-distinct-profile synthetic studies share the observed curve peaking at rank 22 (walk 13/14; ES 0.928571). Reversing donor S8 across all 100 rows moves peaks to rank 20 (16/16 targets, 20/21) versus rank 10 (8/16 targets, G00 to G07, 0.844770). All 256 global-null flips yield 14/256 versus 12/256 absolute ES tails.

## Accessible Alt-Text

### `paired-pathway-donors-hero.png`

Two panels on synthetic eight-donor gene effects. Left: with fixed gene totals of 10 and 7, six of eight donor sums are positive when two decreases overlap, versus all eight when none overlap. Right: raw paired-sum p-values across 56 placements drop from 24/256 to 2/256 while GSEApy receives the same ranking.

### `paired-pathway-rerank-square.png`

Two panels on 16 distinct synthetic target genes in a 100-gene ranking. Top: both studies peak at rank 22 (ES 13/14); reversing donor S8 shifts peaks to rank 20 (0.9524) with shared decreases and rank 10 (0.8448) without them. Bottom: 256 global-null flips yield 14/256 versus 12/256 absolute ES tails.
