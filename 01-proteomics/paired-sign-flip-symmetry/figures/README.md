# Figure Provenance and Reproduction Guide

Both dark-plate figures are rendered strictly from shipped CSV tables in `../tables/` using `../render_figures.py` and `lixfig.py` (`audit == []`, deterministic PNG/SVG/JSON output, symmetric 72 px margins, and zero hardcoded numeric annotation literals).

## 1. Panel-to-Table Lineage

| Figure | Dimensions | Panel | Source CSV files | Columns plotted |
| :--- | :--- | :--- | :--- | :--- |
| `paired-sign-flip-designs-hero.png` | 1600x900 | Panel A (Three synthetic 8x8 swap-assignment grids: 64 from six independent choices, 20 balanced, 2 shared) | `../tables/assignments.csv`, `../tables/designs.csv` | `design`, `treatment_positions`, `observed`, `extreme_for_observed`, `assignments`, `tails`, `observed_p` |
| `paired-sign-flip-designs-hero.png` | 1600x900 | Panel B (5% rejection probabilities for fixed sharp-null outcomes under true vs. 64-pattern rules plus constructed mean-zero skew) | `../tables/designs.csv`, `../tables/skew_null.csv` | `design`, `size_design`, `size_if_full_flips`, `sample_probability_total`, `reject_at_5pct` |
| `paired-sign-flip-panel-square.png` | 1600x1600 | Panel A (Synthetic 6-protein by 6-donor panel BH/BY cutoffs and deliberate one-value P04 D1 log2 edit) | `../tables/panel.csv` | `panel`, `protein`, `tail_count`, `assignments`, `p`, `BH`, `BY`, `BH_call`, `BY_call` |
| `paired-sign-flip-panel-square.png` | 1600x1600 | Panel B (Arithmetic best-case 5% BY cutoff screen across m = 1 to 10,000 proteins vs. minimum donor pairs) | `../tables/resolution.csv` | `proteins`, `two_sided_floor`, `BH_first_possible_rank`, `BY_largest_cutoff`, `BY_first_possible_rank`, `BY_minimum_pairs_for_any_possible_call` |

## 2. How to Re-Render

Set `LIXIVIANT_FONT_DIR` to a directory containing the static Inter (Regular, Medium, SemiBold) and Source Serif 4 (Regular) font files, then run from the companion root directory:

```powershell
python -B render_figures.py
```

Running `render_figures.py` verifies font loading, contrast, text collisions, symmetric outer margins (`min_x >= 72.0` and `max_x <= 1527.0`), and x-tick spacing before exporting deterministic `.png`, `.svg`, and `.json` manifests into `figures/`.

## Accessible Alt-Text

### `paired-sign-flip-designs-hero.png`

Six observed +1 differences give p = 0.03125 under six independent fair choices, p = 0.10 with mandatory three-left balance, and p = 1 for six readings of a single randomized pair. For these fixed outcomes, applying all 64 patterns rejects at 5% on 3.125%, 10%, and 100% of the respective assignments, while design-specific rates are 3.125%, 0%, and 0%. A separate constructed mean-zero population (+1 with probability 0.9, -9 with 0.1) rejects 53.1442% as a test of the mean alone.

### `paired-sign-flip-panel-square.png`

In a synthetic six-protein by six-donor panel, BH selects P01-P04 (adj 0.046875) and BY selects none (adj 0.11484375). After one synthetic P04 D1 log2 intensity changes, neither method selects a protein: BH-adjusted p rises to 0.0625 for P01-P03 and 0.1125 for P04. With six independent donor pairs, the two-sided minimum of 1/32 exceeds every 5% BY cutoff for families of three or more proteins (arithmetic best-case floor across 1 to 10,000 proteins, not a power calculation).
