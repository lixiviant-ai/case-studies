# CRISPR Metastasis Route Aliases — Companion Data & Verification Kit

Companion repository for **[Two incompatible cancer metastasis histories tie at exact minimum cost L* = 6](https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/)**.

## Quick Verification (< 0.1 seconds, Python 3 stdlib only)

```bash
python scripts/verify_metastasis_tie.py
python scripts/run_fitchcount_baseline.py
```

`verify_metastasis_tie.py` independently verifies from the frozen JSON files in `data/` that for every signature clone (`m5k_lg70`, `m5k_lg95`, `m5k_lg83`, `m5k_lg47`, and `m100k_lg20`):

1. Both witness histories are valid rooted binary refinements respecting every declared monophyletic clade in the clone's lineage hierarchy.
2. Every leaf matches its observed anatomical organ from GSE161363 metadata and the root is anchored at primary left lung (`LL`).
3. Both histories attain the exact same minimum migration cost `L*` (e.g., `L* = 6` on `m5k_lg70`, `L* = 8` on `m5k_lg83`, `L* = 5` on `m5k_lg47`, `m5k_lg95`, and `m100k_lg20`).
4. The two tied optimal histories disagree on the exact contested biological route (e.g., 0 vs. 1 metastasis-to-metastasis jumps on `m5k_lg70` and `m5k_lg95`; 0 vs. 1 `M → Liv` jumps on `m5k_lg83`; `RL → M` vs. `M → RL` direction reversal on `m5k_lg47`; 0 vs. 1 `MS → LL` primary reseeding jumps on `m100k_lg20`).

`run_fitchcount_baseline.py` runs fixed-polytomy Sankoff / FitchCount on `m5k_lg70_lineage_hierarchy.json`, reproducing `L* = 6, n_opt = 1` (0% reported uncertainty).

## Contents

- `data/m5k_lg70_lineage_hierarchy.json` — Losslessly monochrome-contracted lineage hierarchy and organ map for hero clone `m5k_lg70` (48 cells across `LL`, `Liv`, `M`, `RL`).
- `data/hero_clone_witness_histories.json` — Frozen hierarchies and tied minimum-cost witness pairs for `m5k_lg70`, `m5k_lg95`, `m5k_lg83`, `m5k_lg47`, and `m100k_lg20`.
- `data/gse161363_23clone_migration_audit.csv` — Complete 23-clone audit table comparing fixed-polytomy FitchCount against Lixiviant `phylo.migration.raw` at `budget_delta = 0` (`L*`) and `budget_delta = 1` (`L* + 1`).
- `data/m5k_cas9_dropout_clade_audit.csv` — Raw Cas9 character-matrix dropout, empirical collision rate, and clade-certification audit across six disseminating `m5k` clones.
- `scripts/verify_metastasis_tie.py` — Zero-dependency standalone verifier.
- `scripts/run_fitchcount_baseline.py` — Standalone fixed-polytomy FitchCount baseline.
- `DATA_PROVENANCE.md` — Upstream GSE161363 / Zenodo provenance and licensing.

## Documentation Links

- Quickstart: https://lixiviant.ai/docs/quickstart/
- Phylogenetics module: https://lixiviant.ai/docs/modules/phylogenetics/
- Migration history workflow: https://lixiviant.ai/docs/modules/phylogenetics/migration-raw/
- Statistical scar lineage workflow: https://lixiviant.ai/docs/modules/phylogenetics/scar-statistical-raw/
- Strict lineage workflow: https://lixiviant.ai/docs/modules/phylogenetics/lineage-strict-raw/
