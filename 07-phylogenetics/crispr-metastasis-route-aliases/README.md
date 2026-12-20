# CRISPR Metastasis Route Aliases — Companion Data & Verification Kit (`GSE161363`)

Companion repository for **[Two Incompatible Cancer Metastasis Histories Tie at Exact Minimum Cost L* = 6](https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/)**.

![Two-panel dark-plate figure auditing cancer metastasis route identifiability across 74 eligible multi-organ mouse lung adenocarcinoma clones in Quinn et al. (Science 2021, GSE161363; 68 all-edges-decided, 6 partial-edge bounded; 49 of 68, 72.1%, carry aliased routes at exact minimum cost L*). Left panel (A): migration schematic for clone m5k_lg70 (48 cells, 9 monochrome clades, L* = 6) contrasting two competing equal-parsimony binary refinements anchored at primary left lung LL: History A routes all six transitions directly from LL (2x M, 3x RL, 1x Liv; solid teal arrows, 0 metastasis-to-metastasis jumps), whereas History B routes LL to M (2x), LL to RL (2x), LL to Liv (1x) in muted grey and adds a dashed coral Liv to RL cascade (1x) at the identical cost L* = 6; a note states fixed-polytomy LL-anchored FitchCount reports L* = 6 and n_opt = 1 (History A only). Right panel (B): horizontal stacked bars comparing forced (solid teal) versus aliased (hatched coral) directed organ-to-organ edges at exact L* across seven signature clones: m5k_lg12 (510 cells, 6 forced, 5 aliased, LL to Liv alias), m5k_lg19 (323 cells, 4 forced, 6 aliased, primary reseeding alias), m5k_lg83 (39 cells, 3 forced, 5 aliased, M to Liv drops from 1.67 to 0), m5k_lg70 (48 cells, 2 forced, 5 aliased, Liv to RL tie), m100k_lg20 (33 cells, 2 forced, 1 aliased, MS to LL drops from 1.67 to 0), and two zero-alias controls: 241-cell m5k_lg23 (6 forced, 0 aliased) and binary m5k_lg97 (27 cells, 3 forced, 0 aliased).](figures/crispr-metastasis-route-aliases-hero.png)

## Headline Results (`GSE161363`, Quinn et al., *Science* 2021)

Across `116` published Cassiopeia lineage trees (`4` xenograft mice, `106` multi-organ clones; `24` exceed `128` contracted clades; `10k` has `8` audited separately), Lixiviant's [`phylo.migration`](https://lixiviant.ai/docs/modules/phylogenetics/migration/) audits all **`74` eligible multi-organ clones** in the primary `5k` (`Sample2`, 4 anatomical groupings) + `100k` (`sampleID`, 6 sites) cohorts (`20` to `510` raw cells, `2` to `119` monochrome clades), paired with [`phylo.lineage.scar`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) (`alpha = 0.05`, `min_clade_size = 2`) on raw Cas9 scar matrices and live [`pycea`](https://github.com/YosefLab/pycea) (`pycea-lineage` v0.4.0) / exact Sankoff FitchCount baselines:

| Slice / Cohort | Exact `k / N (%)` | Key Accounting & Biological Detail | Source Table |
| :--- | :--- | :--- | :--- |
| Primary `5k + 100k` decided at `L*` | **49 / 68 (72.1%)** aliased, 19 / 68 zero-alias | `6/74` hit bounded partial-edge limits (`>= 51/74 = 68.9%`); complete full-feature coverage: `33/50 (66.0%)` | `results/gse161363_migration_5k_100k.csv` |
| Small-clade subset (`<=16` clades, deg `<=4`) | **13 / 23 (56.5%)** at `L*`, **22 / 23 (95.7%)** at `L* + 1` | Only negative control `m100k_lg16` (`L* = 3`) remains zero-alias at `L* + 1` | `results/gse161363_migration_5k_100k.csv` |
| Larger / higher-degree clones (`>16` clades or deg `>4`) | **36 / 45 (80.0%)** aliased at `L*` | Includes `323`-cell `m5k_lg19` (`L* = 15`, `M -> LL` reseeding aliased) and `510`-cell `m5k_lg12` (`L* = 38`, `LL -> Liv` aliased) | `results/gse161363_migration_5k_100k.csv` |
| Allowing one suboptimal step (`L* + 1`) | **66 / 67 (98.5%)** aliased | Only `m100k_lg16` stays alias-free across all `67` decided clones at `L* + 1` | `results/gse161363_migration_5k_100k.csv` |
| Separate `10k` cohort / 6-site `5k` sensitivity | `10k`: **4 / 4** decided (`>= 6/8`); 6-site `m5k_lg97`: `15` aliased | Finer 6-site `sampleID` splitting expands aliasing (`m5k_lg70` `8A`, `m5k_lg83` `19A`, `m5k_lg97` `15A`) | `results/gse161363_migration_10k.csv`, `results/gse161363_migration_5k_6site_sensitivity.csv` |
| Raw Cas9 scar audit (`phylo.lineage.scar`, `alpha = 0.05`) | **68 / 74** supported (`54 / 74` cross-organ) | `0` cross-organ clades on `m5k_lg70` (`7/44`) & `m5k_lg95` (`8/42`); `6/6` focal clones carry four-cell homoplasy quartets | `results/gse161363_scar_audit_all.csv`, `results/m5k_focal6_homoplasy_quartets.json` |

- **Unsampled-primary invariant (`82 / 82` clones):** Whenever primary left lung (`LL`) has zero sampled leaves (`20` of `74` primary clones, e.g., `m100k_lg16` `2 + 1 = 3` and `m5k_lg47` `4 + 1 = 5`), `L* = tree_migration_edges_L_star + 1`. All `82/82` clones satisfy `tree_migration_edges_L_star <= fitch_anchored_LL_L_star`.
- **Positive & negative controls:** Binary positive controls `m5k_lg97` (`3` forced, `0` aliased) and `m5k_lg99` (`3` forced, `0` aliased), large `241`-cell control `m5k_lg23` (`51` clades, degree `12`, `L* = 19`, `6` forced, `0` aliased), negative control `m100k_lg16` (`L* = 3`, `2` forced, `0` aliased at `L*` and `L* + 1`), synthetic pure-primary null (`L* = 2`, `0` aliased), and synthetic scar controls (`1/2` positive vs. `0/1` unscarred null).

## Quick Independent Verification (`< 0.1 s`, Python 3 Stdlib Only)

No third-party packages or Lixiviant API key are required:

```bash
python verify_metastasis_aliases.py
```

`verify_metastasis_aliases.py` independently verifies from `results/`:
1. All `7` equal-parsimony competing binary-refinement pairs (`m5k_lg70`, `m5k_lg95`, `m5k_lg83`, `m5k_lg47`, `m100k_lg20`, `323`-cell `m5k_lg19`, and `510`-cell `m5k_lg12`): valid binary refinements preserving every declared clade, exact leaf organs, `LL` root anchoring, exact `L*` tie, and exact disagreement on the contested migration route.
2. Standalone fixed-polytomy Sankoff / FitchCount baselines (both unanchored default and `LL`-anchored parity) plus live `pycea-lineage` v0.4.0 parity checks (`0.0` normalized diff on `m5k_lg95`/`m5k_lg97`/`m100k_lg20`; binary-Fitch polytomy downpass divergence on `m5k_lg47` `L = 4` vs. exact `3` and `m5k_lg70` `10` solutions vs. `6`).
3. All `74 + 8 = 82` cohort cost invariants, exact denominators, and positive/negative controls.
4. Full `74`-clone `phylo.lineage.scar` clade-interval counts (`68/74` supported, `54/74` cross-organ, `0` cross-organ on `m5k_lg70` and `m5k_lg95`) and all `6/6` focal four-cell single-gain homoplasy quartets (`11`, `10`, `01`, `00`).

## Repository Contents

- `verify_metastasis_aliases.py` — Standalone Python 3 stdlib verifier (`< 0.1 s`, zero Lixiviant dependency).
- `sha256_manifest.json` — Complete SHA-256 integrity manifest covering companion files and upstream GEO/Zenodo sources.
- `inputs/gse161363_upstream_accessions.json` & `inputs/README.md` — Programmatic NCBI GEO (`GSM4905334`–`GSM4905342`) and Zenodo `4243162` checksums and retrieval guide (zero raw GEO bytes redistributed).
- `results/gse161363_migration_5k_100k.csv` — Complete `74`-clone primary migration route audit (`L*` and `L* + 1`).
- `results/gse161363_migration_10k.csv` & `results/gse161363_migration_5k_6site_sensitivity.csv` — Separate `10k` cohort (`8` clones) and 6-site `sampleID` sensitivity (`6` focal `5k` clones).
- `results/gse161363_fitchcount_baseline_all.csv` & `results/pycea_0_4_0_fitchcount_verification.json` — Fixed-polytomy FitchCount (`LL`-anchored & unanchored) and live `pycea-lineage` v0.4.0 comparison records.
- `results/competing_optimal_histories.json` — Seven competing equal-parsimony binary-refinement pairs verified by `verify_metastasis_aliases.py`.
- `results/gse161363_scar_audit_all.csv`, `results/m5k_focal6_scar_audit.csv`, & `results/m5k_focal6_homoplasy_quartets.json` — `74`-clone `phylo.lineage.scar` audit and all `6/6` focal four-cell homoplasy quartets.
- `results/synthetic_null_control_migration.json`, `results/synthetic_scar_controls.json`, `results/citations_verified.json`, & `results/upstream_tools_currency.json` — Controls, Crossref-verified DOIs, and upstream software release currency.
- `lixiviant_request_migration.json` & `lixiviant_request_scar.json` — Documented live API request templates for `phylo.migration` and `phylo.lineage.scar`.
- `figures/` — Dark-plate hero (`crispr-metastasis-route-aliases-hero.{png,svg,json}`), square scale micro-visual (`crispr-metastasis-route-aliases-scale-square.{png,svg,json}`), `render_figures.py`, `lixfig.py`, and `README.md`.
- `DATA_PROVENANCE.md`, `AGENTS.md`, `SKILL.md` — Provenance ledger and agent workflow rules.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/
- **Lixiviant Workflows:**
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `pycea` (`pycea-lineage`) v0.4.0 (`https://github.com/YosefLab/pycea`, `https://pypi.org/project/pycea-lineage/`), `Cassiopeia` (`cassiopeia-lineage`) v3.0.0 (`https://github.com/YosefLab/Cassiopeia`, `https://pypi.org/project/cassiopeia-lineage/`), `MACHINA` `ac71282ffe` (`https://github.com/raphael-group/machina`), `Startle` v1.1.0 (`https://github.com/raphael-group/startle`)
- **Primary Dataset & License:** Quinn et al. (*Science*, 2021), `GSE161363` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363`, `GSM4905334`–`GSM4905342`; Zenodo `4243162` `https://zenodo.org/records/4243162`, DOI `https://doi.org/10.1126/science.abc1944` and `https://doi.org/10.5281/zenodo.4243162`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
