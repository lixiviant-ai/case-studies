# Publication Figures — CRISPR Metastasis Route Aliases (`GSE161363`)

Both figures are rendered deterministically in Lixiviant's dark-plate theme (`lixfig.py`, `lx.use("plate")`, `strict=True`, `audit == []`) strictly from the sanitized CSV and JSON tables in `../results/`.

## Panel-to-Data Traceability

### 1. `crispr-metastasis-route-aliases-hero.{png,svg,json}` (`1600×900`, `16:9`)

- **Panel A (Competing equal-parsimony histories on `m5k_lg70` at `L* = 6`):**
  - Source: `../results/competing_optimal_histories.json` (`m5k_lg70.history_without` and `m5k_lg70.history_with`).
  - Compares pure parallel primary seeding (`LL→M 2×`, `LL→RL 3×`, `LL→Liv 1×`; `0` metastasis-to-metastasis jumps) against the liver-to-right-lung cascade (`LL→M 2×`, `LL→RL 2×`, `LL→Liv 1×`, `Liv→RL 1×`; `1` metastasis-to-metastasis jump) at exact `L* = 6`.
  - Fixed-polytomy baseline note (`L* = 6, n_opt = 1` under `LL`-anchored FitchCount) traces to `../results/gse161363_migration_5k_100k.csv` (`m5k_lg70`).
- **Panel B (Forced vs. aliased directed edges at `L*` across seven signature clones):**
  - Source: `../results/gse161363_migration_5k_100k.csv` columns `clone_id`, `total_cells`, `forced_directed_edges_d0`, `aliased_directed_edges_d0`.
  - Rows: `m5k_lg12` (`6F / 5A`), `m5k_lg19` (`4F / 6A`), `m5k_lg83` (`3F / 5A`), `m5k_lg70` (`2F / 5A`), `m100k_lg20` (`2F / 1A`), large zero-alias control `m5k_lg23` (`6F / 0A`), and binary control `m5k_lg97` (`3F / 0A`).
  - Secondary encoding beyond hue: solid teal bars for forced edges vs. diagonally hatched coral bars separated by a ground-colour gap for aliased edges, paired with direct numeric labels.

### 2. `crispr-metastasis-route-aliases-scale-square.{png,svg,json}` (`1600×1600`, `1:1`)

- **Panel A (Aliasing share across clone size and migration budget):**
  - Source: `../results/gse161363_migration_5k_100k.csv` columns `small_clade_subset`, `audit_coverage_d0`, `aliased_directed_edges_d0`, `audit_coverage_d1`, `aliased_directed_edges_d1`.
  - Bars: `56.5%` (`13/23`), `72.1%` (`49/68`), `80.0%` (`36/45`), and `98.5%` (`66/67` at `L* + 1`).
- **Panel B (Individual clone scatter across all 68 all-edges-decided clones + Cas9 scar cross-check):**
  - Source: `../results/gse161363_migration_5k_100k.csv` (`total_cells`, `aliased_directed_edges_d0`) and `../results/gse161363_scar_audit_all.csv` (`supported_clade_intervals_alpha_0_05`, `cross_organ_supported_intervals`).
  - Secondary encoding beyond hue: coral upward triangles for aliased clones (`49`), teal circles for zero-alias clones (`19`), and hollow cream rings disclosing exact coordinate ties (`4` clones at `27` cells, `0` aliased; `2` clones at `63` cells, `6` aliased) without offsetting measured coordinates.

## Re-rendering

```bash
# Set LIXIVIANT_FONT_DIR to a folder containing Inter (400/500/600) and Source Serif 4 (400)
python render_figures.py
```

Each `.json` manifest records exact output and input SHA-256 checksums, dimensions, theme, and `audit: []`.
