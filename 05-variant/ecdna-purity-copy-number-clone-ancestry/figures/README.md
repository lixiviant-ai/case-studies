# Figure Provenance and Reproduction Guide

Both dark-plate figures are rendered strictly from shipped CSV tables using `render_figures.py` and `lixfig.py` (`audit == []`, deterministic metadata, symmetric 72 px margins, and zero hardcoded numeric values).

## 1. Panel-to-Table Lineage

| Figure | Dimensions | Panel | Source CSV files | Columns plotted |
| :--- | :--- | :--- | :--- | :--- |
| `ecdna-carrier-fraction-hero.png` | 1600x900 | Panel A (HGSOC `p2` local CCF contrast; ecDNA unmeasured) | `../results/regional_contrasts.csv`, `../selected_counts.csv` | `marker`, `m_ro1`, `m_ro2`, `f_ro1`, `f_ro2`, `ro2_minus_ro1`, `rectangle_low`, `rectangle_high`, `alt`, `depth` |
| `ecdna-carrier-fraction-hero.png` | 1600x900 | Panel B (Hypothetical 1,000-cell ecDNA dosage tie) | `../results/hypothetical_dosage.csv` | `scenario`, `all_cells`, `tumour_cells`, `lineage_marker_vaf`, `extra_copies_per_carrier`, `mean_target_copies_per_cell`, `carrier_fraction_in_cancer` |
| `ecdna-carrier-overlap-square.png` | 1600x1600 | Panel A (HGSOC `p2` m = 2 nested vs. disjoint mixtures; ecDNA unmeasured) | `../results/same_bulk_mixtures.csv`, `../results/purity_sensitivity.csv` | `region`, `arrangement`, `neither`, `ESRRG_only`, `GLIS3_only`, `both`, `cutoff_ro1_purity`, `sum_at_0.496` |
| `ecdna-carrier-overlap-square.png` | 1600x1600 | Panel B (Separate cohorts with distinct outcomes, no shared accuracy scale, plus 16 offline synthetic examples) | `../results/graph_spans.csv`, `../results/dilution_pairs.csv`, `../results/paired_modes.csv`, `../tables/synthetic_workflow_verification.csv` | `graphs`, `bases`, `separated_mapped`, `type`, `wide_low`, `anchored_low`, `split_wgs_t`, `split_wgs`, `independent_replay_verified` |

## 2. How to Re-Render

Set `LIXIVIANT_FONT_DIR` to a directory containing the static Inter (Regular, Medium, SemiBold) and Source Serif 4 (Regular) font files, then run from this folder:

```powershell
python -B render_figures.py
```

Running `render_figures.py` audits typography, contrast, text collisions, symmetric margins (`min_x >= 72.0` and `max_x <= 1527.0`), and x-tick spacing before writing deterministic `.png`, `.svg`, and `.json` manifests.

## Accessible Alt-Text

### `ecdna-carrier-fraction-hero.png`

Left panel, four rows from two ovarian tumor regions in case p2 contain no ecDNA measurement. The estimated ESRRG carrier fraction in ro2 is 17.9 percentage points lower than in ro1 with two mutant copies in both, or 14.4 points higher with one in ro2. GLIS3 is 40.0 points lower with two copies in both. Right, a separate hypothetical example shows 4.4 to 3.2 mean target copies per sampled cell as the ecDNA carrier share among cancer cells goes from 25% to 12.5%, 25% or 50%.

### `ecdna-carrier-overlap-square.png`

Top, constructed mixtures fit the same two marker fractions in each p2 region. In ro1, 45.7% or zero of the cancer cells carry both markers. These rows do not measure ecDNA. Below, separate studies use different outcomes. The span model separated 0 of 22 ecDNA-labeled cyclic graphs at the four tested spans without a host junction. At 20 kb it separated 2 of all 34 cyclic graphs, both from HCC827. Narrowing purity ranges ruled out a 50-point drop at 3 of 8 loci, up from 0 of 8. Among four tools, labels differed for 14 of 24 clone pairs per mode.
