# Publication Figure Captions and Alt-Text (`rna-seq-sample-sheet-deseq2`)

## `rna-seq-sample-sheet-hero.png` (1600x900)

**Caption:** Descriptive mean-CPM shortlist stability on the seven-library Drosophila pasilla example (8,148 retained genes; 284 starting at least twofold in either direction). Left: across all 6 layout-preserving single exchanges, 244 keep direction yet dip below twofold at least once, 36 reverse only below twofold, 4 reverse at least twofold once or more, and 0 hold twofold in the original direction across all 6 swaps (265 of 284 ruled out by starting ratio alone). Right: per-swap retention spans 26 to 43 genes (highlighting L02/L03 at 26 kept, 2,324 direction reversals across 8,148 genes, and 46 genes in the fresh list including 18 newcomers), while 6-label positional assignment keeps 0 in the original direction (reversing all 284 initial genes, 147 twofold in the opposite direction, and 6,912 of 8,148 overall). Descriptive CPM comparisons, not DESeq2 significance.

**Alt-Text:** Two panels on 284 initial >=2x mean-CPM genes in pasilla (7 libraries, 8,148 retained). Left: across 6 single swaps, 244 keep direction yet dip <2x, 36 reverse <2x, 4 reverse >=2x, and 0 hold >=2x in all 6 (265/284 ruled out by ratio). Right: L02/L03 keeps 26/284 (2,324 rev); positional keeps 0 (6,912 rev, 147 >=2x).

## `rna-seq-design-cuts-square.png` (1600x1600)

**Caption:** Minimum row losses (teal) versus whole-batch losses (coral hatched) that disconnect D5 versus M8 under additive ~ batch + condition across 9 hypothetical Quartet-inspired reference-material layouts (45 to 90 repeats, not biological donors). Zero means already unsupported. Top: full-rank add_2 still breaks on losing 1 row (bridge1 or bridge2) or 1 batch (B05 or B10), and split + D6 breaks on losing the 5 D5 batches or the 5 M8 batches (losing all 5 F7 batches leaves D5 versus M8 intact). Bottom: with prior batches closed, placing 6 new repeats in 1 new batch leaves N1 critical (2 rows, 1 batch), whereas splitting them across 2 new batches increases the minimum whole-batch loss from 1 to 2 while minimum row loss stays at 2. Structural estimability cuts only, not power or replication guidance.

**Alt-Text:** Two bar panels on 9 Quartet-inspired reference-repeat layouts (45 to 90 repeats, not donors) showing minimum row and batch cuts before D5 vs. M8 breaks (0 = already unsupported). Top: full-rank add_2 breaks at 1 row or batch; split + D6 breaks at 5 D5 or M8 batches vs. 15 rows. Bottom: 6 new rows in 2 batches lift batch cut from 1 to 2.
