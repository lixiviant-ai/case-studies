# Figure Provenance and Reproduction Guide

Both dark-plate figures are rendered strictly from shipped CSV tables using `../scripts/render_figures.py` and `lixfig.py` (`audit == []`, deterministic metadata, symmetric 72 px margins, and zero hardcoded numeric values).

## 1. Panel-to-Table Lineage

| Figure | Dimensions | Panel | Source CSV files | Columns plotted |
| :--- | :--- | :--- | :--- | :--- |
| `paired-donor-omissions-hero.png` | 1600x900 | Panel A (Full 10,029-gene family single-run refit counts at raw p <= 1/64 vs. 3,135 cutoff) | `../tables/omissions.csv`, `../tables/tiers.csv` | `run`, `family`, `le_1_64`, `at_min`, `margin_at_min`, `required`, `BH_calls` |
| `paired-donor-omissions-hero.png` | 1600x900 | Panel B (Original 3,139 calls tracked across all 8 refits: sign, raw p < 0.05, 2,420 at 1/64 min., and 0 BH calls) | `../tables/omissions.csv`, `../tables/retention.csv` | `BH_calls`, `all_eight_keep_direction`, `all_eight_raw`, `all_eight_first_group_still_at_min` |
| `paired-donor-c1qb-rank-square.png` | 1600x1600 | Panel A (C1QB pair-2 D107 zero-zero omission, fixed size factors; net -441: 574 left, 133 entered) | `../tables/markers.csv`, `../tables/omissions.csv` | `run`, `gene`, `positive`, `zero`, `p`, `bh_adjusted`, `le_1_64`, `from_first`, `from_second`, `from_others` |
| `paired-donor-c1qb-rank-square.png` | 1600x1600 | Panel B (Separate all-8-pair check: 61-cell JUN boundary reassignment; 565 same raw p, 196 of those keep all 16 counts) | `../tables/markers.csv`, `../tables/omissions.csv`, `../tables/reassignments.csv` | `run`, `gene`, `p`, `bh_adjusted`, `le_1_64`, `BH_calls`, `lost`, `gained`, `lost_same_raw`, `lost_same_raw_and_counts` |

## 2. How to Re-Render

Set `LIXIVIANT_FONT_DIR` to a folder containing the static Inter (Regular, Medium, SemiBold) and Source Serif 4 (Regular) font files, then run from the companion root directory:

```powershell
python -B scripts/render_figures.py
```

Running `scripts/render_figures.py` verifies font loading, contrast, text collisions, symmetric outer margins (`min_x >= 72.0` and `max_x <= 1527.0`), and x-tick spacing before exporting deterministic `.png`, `.svg`, and `.json` manifests into `figures/`.

## Accessible Alt-Text

### `paired-donor-omissions-hero.png`

Two panels for 10,029 GSE96583 CD14+ monocyte genes tested by paired sign-flips and 5% BH. Left: full-family single-run counts at raw p at or below 1/64 against the 3,135-gene cutoff. All 8 pairs reach 3,139 (+4 margin), while each refitted omission (Pairs 1 to 8, D101 to D1488) reaches 2,565 to 2,852 (283 to 570 short). Right: original 3,139 baseline calls tracked across all 8 refits. All 3,139 keep their mean sign, 3,129 keep raw p below 0.05 in every refit, and 2,420 reach the 1/64 minimum in every refit, yet 5% BH calls fall to 0 in every refit and fixed-factor run.

### `paired-donor-c1qb-rank-square.png`

Two separated panels tracking C1QB (10,029 GSE96583 monocyte genes, raw p fixed at 1/64) against the 0.05 BH cutoff. Top: omitting zero-zero pair 2 (D107) with fixed size factors leaves raw p at 1/64 (4/256 to 2/128), shifts genes at or below 1/64 from 3,139 to 2,698 (net -441: 574 left, 133 entered), and raises BH-adjusted p from 0.049921 (called) to 0.058081 (not called). Bottom: separate all-8-pair check after a 61-cell JUN boundary reassignment, zoomed near 0.05. C1QB keeps all 16 counts and raw p = 1/64; BH-adjusted p shifts from 0.049921 (original, 3,139 calls) to 0.049763 (fixed, 3,149 calls) and 0.050113 (refit, 2,467 calls).
