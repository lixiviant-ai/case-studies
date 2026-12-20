# Figures — HG002 Callset Equivalence & Phasing Audit

Both plates are rendered directly from the sanitized companion data tables using `lixfig.py` (`plate` dark theme, deterministic PNG + path-outlined SVG + JSON manifest, `audit == []`).

## Panel-to-Table Map

1. **`hg002-equivalence-phasing-hero.png` (`1600×900`):**
   - **Left panel:** `PRKCG` (`W0422`, `chr19:53,892,727–53,892,817`) coordinates and edits from `../inputs/hg002_showcase_loci.json` (`part_a_exact_equivalent`).
   - **Right panel:** Single-molecule `PacBio HiFi 48×` spanning read counts and 30× Illumina zero-bridge status for `GALT`, `ZNF469`, and `ECHS1` from `../inputs/hg002_showcase_loci.json` (`part_b_cis_trans_ties`).
2. **`hg002-cmrg-audit-summary.png` (`1600×1600`):**
   - **Top panel:** 120 mutually discordant `CMRG` windows (`both_callers_disc == True`) grouped by `lixiviant_relation` and `t2t_q100_match` from `../callset_window_comparison.csv`.
   - **Bottom panel:** All 372 row-concordant coding pairs across 70 `CMRG` genes (48/48 components, 0 capped) grouped by `lixiviant_verdict_q30`, `whatshap_verdict`, `short_read_connected`, and `t2t_q100_truth_phase` from `../cmrg_phasing_audit_summary.csv`.

## Re-rendering Locally

Install static Inter (400, 500, 600) and Source Serif 4 (400) font files in a local folder, point `LIXIVIANT_FONT_DIR` to that folder, and run:

```bash
python3 make_figures.py
```
