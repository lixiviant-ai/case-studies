# Figures & Provenance

Both publication dark-plate figures are rendered deterministically from the sanitized summary tables in `../results/` using `render_figures.py` and the local copy of `lixfig.py` (`lx.use("plate", strict_fonts=True)`, `lx.save(..., strict=True)`, `audit: []`).

## Rendered Figures & Table Provenance

| Figure | Dimensions | Panels & Source Tables / Columns |
|---|---|---|
| `crispr-multisite-excision-cassiopeia-startle-hero.png` (`.svg`, `.json`) | `1600 × 900` | **Panel A (Flattened 6-column matrix & winner tree):** 4-cell observed CIGAR states from `../results/telling_subclone_example.csv` (`cell_label`, `cassette_role`, `r1`, `r2`, `r3`); 10-tumor `Cassiopeia 3.0.0` greedy flip totals from `../results/summary_metrics.csv` (`cassiopeia3_greedy_flat_clades`, `cassiopeia3_greedy_flipped_clades`, `cassiopeia3_greedy_flipped_pct`, `physical_cassettes`). **Panel B (Physical cassette schematic & exact 12 vs. 12 tie):** physical excision/overwrite tie verified by `../check_competing_histories.py`; flattened scar interval and conflict totals from `../results/summary_metrics.csv` (`flattened_scar_empirical_clade_intervals`, `flattened_scar_crossing_conflicts`, `physical_cassette_resolved_clades`); atlas-wide 109-tumor scope from `../results/atlas_133_envelope.csv` (`in_live_384x48_scope`, `resolved_clades`, `edited_rows`, `spanning_excision_rows`). |
| `crispr-multisite-excision-cassiopeia-startle-micro.png` (`.svg`, `.json`) | `1600 × 1600` | **Panel A (Per-tumor clade flip rates across solvers):** all 10 focal tumors ranked by `cassiopeia3_greedy_flipped_pct` from `../results/summary_metrics.csv` (`tumor_id`, `physical_cassettes`, `spanning_excision_pct`, `cassiopeia3_greedy_flipped_pct`, `cassiopeia3_nj_flipped_pct`, `startle_weighted_flat_clades`, `startle_weighted_flipped_clades`, `duplicate_column_entries_removed`). **Panel B (Flattened scar intervals vs. physical cassette clades & synthetic 16×48 controls):** per-tumor `flattened_scar_empirical_clade_intervals`, `flattened_scar_crossing_conflicts`, and `physical_cassette_resolved_clades` from `../results/summary_metrics.csv`, paired with the synthetic `16 × 48` positive (`12/12`) and null (`0/12`) controls from `../results/clade_audit_summary.csv`. |

## Re-Running Locally

```bash
# Point to a folder containing static Inter (400/500/600) and Source Serif 4 (400) fonts
export LIXIVIANT_FONT_DIR=/path/to/fonts
python -B render_figures.py
```

Font binaries are intentionally omitted from this public repository. Each `.svg` converts text to outlines (`svg.fonttype: path`) so vector displays render identically on machines without Inter or Source Serif 4 installed, and each `.json` manifest records exact SHA-256 hashes of both input tables and output files alongside `"audit": []`.
