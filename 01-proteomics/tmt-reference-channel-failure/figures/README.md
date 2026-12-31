# Publication Figures (`tmt-reference-channel-failure`)

Both dark-plate figures are rendered deterministically from `../results/*.csv` and `../tables/*` using `render_figures.py` and the bundled `lixfig.py` theme module (zero hardcoded data literals, symmetric 72 px canvas margins, `audit == []`, path-outlined SVG exports, and SHA-256 input manifests).

## Regenerating Artwork Locally

A figure-manifest check (`verify_companion.py`) verifies saved digests and `audit == []` without redrawing images. To regenerate both PNG and SVG figures from scratch, install Matplotlib 3.10+ (plus Inter and Source Serif 4 fonts pointed to by `LIXIVIANT_FONT_DIR`) and run:

```sh
python -B render_figures.py
```

## Panel-to-Table Data Traceability

### 1. `tmt-reference-audit-hero.png` (1600x900, Hero)
- **Panel A (Left):** Simulated single-reference omission shift counts out of 100 comparisons (0.025, 0.05, 0.10, and 0.20 log2; 20 of 400 omission tests >0.10 from 3 of 50 protein-mixture groups), comparisons changing sign at least once (42 of 100; 1 of 29 outside ±0.10), and duplicate reference gaps exceeding 0.06 log2 (23 of 50 unadjusted, 24 of 50 sample-loading), read from `../results/sensitivity.csv`, `../results/known_deletions.csv`, `../results/agreement_screen.csv`, and `../tables/irs_summary.json`.
- **Panel B (Right):** Unadjusted feasible log2 ranges at ±0.03 per three-run reference summary for Q9UGP8 M1 minus M4 (k = 1 split across an infeasible hole containing intact +0.094 and descriptive midpoint +0.101), Q9Y450 M2 minus M3 (k = 1 incompatible badge plus k = 2 three-piece range excluding zero), and P04406 M1 minus M3 (positive on the unadjusted check, span 0.127 log2, >=28 complete groups/run), read from `../results/protein_pairs.csv`, `../results/run_summary.csv`, and `../tables/audit_workflow_verification.csv`.

### 2. `tmt-reference-design-square.png` (1600x1600, Square)
- **Panel A (Top):** Hypothetical 5-plex TMT10 non-reference positions comparing protecting A–B only (9 pairs uncovered) against protecting all 10 pairs across 0 faults, 1 identified loss (+3 positions), and 1 unidentified error (+6 positions) beside a 5-plex, 43-position demand line, read from `../results/capacity.csv`.
- **Panel B (Bottom):** Separated one-spare A/B price menu under 1 identified loss (3 units at 0.12, 9 units at 0.08, no 1-spare layout passes at 0.06; no-loss frontier 0, 4, 9, and 9 units at 0.12, 0.08, 0.06, and 0.04 log2), a distinct callout card for the separate four-spare standard-only plan (6 units meeting 0.12 under 1 unidentified error; no 1-spare layout guarantees a finite worst-case span, and neither 0.08 nor 0.06 is achievable without tighter spares), and the coral QC reality check (±0.03 vs. 23 of 50 unadjusted / 24 of 50 sample-loading gaps), read from `../results/price_frontier.csv`, `../results/price_menu.csv`, `../results/agreement_screen.csv`, `../tables/design_workflow_verification.csv`, and `../tables/irs_summary.json`.

## Accessible Alt-Text (X-Compliant <= 1,000 Chars)

### `tmt-reference-audit-hero.png`
Simulated omissions in ten proteins. Of 100 comparisons, 79, 36, 11 and 0 moved by more than 0.025, 0.05, 0.10 and 0.20 log2. The unadjusted ranges use ±0.03 per sound reference. With one possible bad copy, Q9UGP8's estimate lies between two ranges, Q9Y450 has no compatible range and P04406 stays positive. Allowing two errors gives Q9Y450 three ranges.

### `tmt-reference-design-square.png`
Five hypothetical TMT10 plexes have 45 non-reference positions initially. Protecting A-B alone versus all pairs leaves 43 versus 40 after allowing one identified loss, or 41 versus 35 for one unidentified error. With one spare per plex, identified-loss protection costs 3 units at a 0.12 log2 span and 9 at 0.08. A separate six-unit plan for an unidentified error needs four spares. Prices and bounds are illustrative.
