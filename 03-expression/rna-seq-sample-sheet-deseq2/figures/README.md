# Publication Figures (`rna-seq-sample-sheet-deseq2`)

Both dark-plate figures are rendered deterministically from `../shortlist_results/`, `../results/`, and `../Shortlist_Methods.md` by `../render_figures.py` using the bundled `lixfig.py` theme module (zero hardcoded empirical literals, symmetric 72 px canvas margins, `audit == []`, path-outlined SVG exports, and SHA-256 input manifests).

## Re-running Locally

Install Matplotlib 3.10+, set `LIXIVIANT_FONT_DIR` to a local folder holding static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run from the companion root:

```sh
python -B render_figures.py
```

## Panel-to-Table Data Traceability

### 1. `rna-seq-sample-sheet-hero.png` (1600x900, Hero)

- **Panel A (Left):** Mutually exclusive fate of the 284 initial twofold mean-CPM genes across all 6 layout-preserving single exchanges read from `../shortlist_results/shortlist.csv` (`ordinary_means`: 244 kept direction yet dipped below twofold at least once, 36 reversed only below twofold, 4 reversed at least twofold once or more, and 0 kept both direction and twofold in all 6 swaps), annotated with the starting-ratio design bound (265 of 284 below 16/3 or 15/2) and the `L02`/`L03` recomputed list (46 genes: 26 kept, 2 reversed, 18 newcomers) from `../Shortlist_Methods.md`.
- **Panel B (Right):** Per-swap same-direction twofold retention (of 284) and all-8,148 direction reversals for all 6 single exchanges (`U1/T1` 43, `U4/T3` 39, `U3/T3` 37, `U3/T2` 31, `U4/T2` 30, highlighting `L02/L03` `U2/T1` at 26 kept, 2,324 reversals, 2 twofold both ways) separated above the 6-label positional error (0 retained, 6,912 of 8,148 reversals, 147 twofold both ways), read from `../shortlist_results/scenarios.csv` and `../results/sensitivity.csv`.
- **Caption:** Descriptive mean-CPM shortlist stability on the seven-library Drosophila pasilla example (8,148 retained genes; 284 starting at least twofold in either direction). Left: across all 6 layout-preserving single exchanges, 244 keep direction yet dip below twofold at least once, 36 reverse only below twofold, 4 reverse at least twofold once or more, and 0 hold twofold in the original direction across all 6 swaps (265 of 284 ruled out by starting ratio alone). Right: per-swap retention spans 26 to 43 genes (highlighting L02/L03 at 26 kept, 2,324 direction reversals across 8,148 genes, and 46 genes in the fresh list including 18 newcomers), while 6-label positional assignment keeps 0 in the original direction (reversing all 284 initial genes, 147 twofold in the opposite direction, and 6,912 of 8,148 overall). Descriptive CPM comparisons, not DESeq2 significance.

### 2. `rna-seq-design-cuts-square.png` (1600x1600, Square)

- **Panel A (Top):** Minimum row losses versus minimum whole-batch losses to disconnect `D5` versus `M8` under additive `~ batch + condition` across 6 hypothetical Quartet-inspired reference-material layouts (`split`, `add_1`, `add_2`, `add_3`, `with_reference`, `balanced`; 45 to 90 reference repeats, not biological donors) read from `../results/design.csv`, marking zero explicitly as already unsupported and clarifying that `with_reference` breaks on losing the 5 `D5` batches or the 5 `M8` batches (losing all 5 `F7` batches leaves `D5` versus `M8` intact).
- **Panel B (Bottom):** Closed-batch additions onto `split` (`new_abc`, `new_double`, `two_new`) read from `../results/design.csv`, contrasting 1 per group in 1 new batch (48 rows: 1 row / 1 batch, `N1` critical), 2 per group in 1 new batch (51 rows: 2 rows / 1 batch, `N1` still critical), and 1 per group across 2 new batches (51 rows: 2 rows / 2 batches, surviving any single row or whole-batch loss).
- **Caption:** Minimum row losses (teal) versus whole-batch losses (coral hatched) that disconnect D5 versus M8 under additive ~ batch + condition across 9 hypothetical Quartet-inspired reference-material layouts (45 to 90 repeats, not biological donors). Zero means already unsupported. Top: full-rank add_2 still breaks on losing 1 row (bridge1 or bridge2) or 1 batch (B05 or B10), and split + D6 breaks on losing the 5 D5 batches or the 5 M8 batches (losing all 5 F7 batches leaves D5 versus M8 intact). Bottom: with prior batches closed, placing 6 new repeats in 1 new batch leaves N1 critical (2 rows, 1 batch), whereas splitting them across 2 new batches increases the minimum whole-batch loss from 1 to 2 while minimum row loss stays at 2. Structural estimability cuts only, not power or replication guidance.

## Accessible Alt-Text

### `rna-seq-sample-sheet-hero.png`

Two panels on 284 initial >=2x mean-CPM genes in pasilla (7 libraries, 8,148 retained). Left: across 6 single swaps, 244 keep direction yet dip <2x, 36 reverse <2x, 4 reverse >=2x, and 0 hold >=2x in all 6 (265/284 ruled out by ratio). Right: L02/L03 keeps 26/284 (2,324 rev); positional keeps 0 (6,912 rev, 147 >=2x).

### `rna-seq-design-cuts-square.png`

Two bar panels on 9 Quartet-inspired reference-repeat layouts (45 to 90 repeats, not donors) showing minimum row and batch cuts before D5 vs. M8 breaks (0 = already unsupported). Top: full-rank add_2 breaks at 1 row or batch; split + D6 breaks at 5 D5 or M8 batches vs. 15 rows. Bottom: 6 new rows in 2 batches lift batch cut from 1 to 2.
