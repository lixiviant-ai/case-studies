# Figures Provenance and Regeneration

Both dark-plate publication figures are rendered directly from the companion CSV tables under `../results/` using `render_figures.py` and `lixfig.py` (`lx.use("plate", strict_fonts=True)`, `audit == []`, symmetric 72 px canvas margins).

## Figure-to-Table Map

| Figure | Dimensions | Source tables in `../results/` | Panels |
| :--- | :---: | :--- | :--- |
| `pathway-selection-five-swaps-hero.png` (`.svg`, `.json`) | 1600 x 900 | `panels.csv`, `genes.csv`, `subsets.csv` | Left: 10-row `keep_then_add` cumulative build (514 kept, 912 total, 59 omitted of 971). Right: 5 dropped nested BH rows (COL1A1 7 to 3 rows) and 971-hit transition (514 kept, 0 lost, 398 gained, 59 omitted; 912 of 3,811 selected, 23.9%). |
| `pathway-selection-label-budget.png` (`.svg`, `.json`) | 1600 x 900 | `frontier.csv`, `baselines_extended.csv`, `restore_59.csv`, `pins.csv` | Left: 1 to 19 slot budget frontier (exact max equals greedy vs. full-BH ranking and tenth-place tie 436). Right: ten-row rules and MYH10 / Smooth Muscle trade-offs (912, 906, 897, 890, 886, 826, 514, 436) pairing solid vs. hatched fills with explicit loss counts from the original 514 ranked hits. |

## Regeneration Command

Install `matplotlib==3.10.8` and `numpy==2.3.5` (from `../requirements-optional.txt`), set `LIXIVIANT_FONT_DIR` to a folder containing static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run:

```sh
python -B figures/render_figures.py
```

Both `.json` manifests record SHA-256 hashes of every rendered PNG, SVG, and input CSV table alongside an empty `audit` list.

## Accessible Alt-Text

### `pathway-selection-five-swaps-hero.png`
Two-panel dark chart of 58 Reactome 98 pathways (971 shortlist hits) in GSE52778 airway smooth muscle. Left: 5 kept BH rows cover 514 hits, and 5 added rows raise the total to 642, 758, 816, 872, and 912, leaving 59 omitted. Right: 5 dropped BH rows (28-46 hits) are nested in kept rows (COL1A1 drops from 7 to 3 rows); 514 stay, 0 lost, 398 gained.

### `pathway-selection-label-budget.png`
Two-panel dark chart of the 58-pathway Reactome 98 shortlist (971 hits) in GSE52778. Left: exact max equals greedy across 1 to 19 slots (912 at 10, 930 at 11, 970 at 18, 971 at 19), above full-BH ranking (514 or 436 at 10; 814 at 19). Right: ten-row rules and swaps (912, MYH10 906 or 890, Smooth Muscle 897, refill 886, largest 826, BH 514/436).
