# KP-Tracer CRISPR Lineage Clade Ambiguity — Companion Data & Verification Kit

Companion repository for **[Same KP-Tracer CRISPR Barcodes, Two Equally Valid Tumor Trees](https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/)**.

## Quick Verification (< 50 ms, Python 3 stdlib only)

```bash
python verify_clade_tie.py
```

`verify_clade_tie.py` independently checks three pairs of strictly binary Newick trees against derived complete-observation KP-Tracer barcode matrices from Yang et al. (*Cell* 2022; `GSE191015`, Zenodo `5847462`, `CC BY 4.0`):

1. **`3457_Apc_T4_Fam` — Metastatic Clade `M15` (`228 / 430 = 53.0%` complete cells; `15` profiles / `217` cells across primary `T4` and metastases `L1` and `L2`; reported by all 6 baseline configurations and Yang et al.'s published tree):** Strictly binary `Tree A` (keeping `M15` monophyletic) and strictly binary `Tree B` (pulling the dominant `190`-cell shared primary/metastasis profile `L36.AAAGCAATCACAACGT-1` out of `M15` and pairing it with primary-only `L36.CCACGGAGTTAAGAAC-1`) both attain `<= 2` origins per scar state, the **exact global minimum unweighted parsimony score `29`** (`23` single-gain + `3` double-gain scars, matching `Startle 1.0` and `Cassiopeia 2.1.0`), and the **exact same prior-weighted score `59.0861`** under Yang et al.'s published empirical priors.
2. **`3732_Lkb1_T1` — Clade `C4` (`23 / 3,404` complete cells; `4` profiles / `8` cells, reported by both `Startle 1.0` and `Cassiopeia 2.1.0`):** Strictly binary `Tree A` (containing `C4`) and strictly binary `Tree B` (pairing `L7.CGACCTTTCTGCGGCA-1` with outside profile `L7.GAGCAGATCGCCAGCA-1`) illustrate an equal-score `k <= 2` feasibility pair matching identically across every single one of the 65 observed scar states (`33` single-gain + `32` double-gain = `97` total origins; `194.6871` prior-weighted; note that unbounded `Startle` reaches `74` origins by assigning `k = 3` origins to `r1 = 3` and `r23 = 2`).
3. **`3732_Lkb1_T1` — Clade `C5` (`5` profiles / `9` cells, reported by all 6 `Startle`/`Cassiopeia` configurations and Yang et al.'s published tree):** Strictly binary `Tree A` (`97` origins) and `Tree B` (`100` origins, crossing `C5` with the four-profile sister clade) both fit 100% of observed scars within `<= 2` origins per state.

## Reproduce From Upstream Zenodo `5847462`

```bash
python fetch_and_prepare.py --out-dir ./prepared_data
python run_baselines.py \
  --matrix ./prepared_data/complete_matrices/3457_Apc_T4_Fam_complete_profiles.csv \
  --priors-pkl ./prepared_data/raw_trees/3457_Apc_T4_Fam_priors.pkl \
  --startle-bin /path/to/startle \
  --out-dir ./baseline_out
```

## Contents

- `verify_clade_tie.py` — Zero-dependency pure-Python stdlib verifier (MIT License).
- `fetch_and_prepare.py` — Downloads Zenodo `5847462` with SHA-256 verification and regenerates all 15 complete-observation deduplicated matrices.
- `run_baselines.py` — Reproduces pinned `Startle 1.0` and `Cassiopeia 2.1.0` runs on identical matrices.
- `outputs/clade_audit_summary.csv` — Sanitized clade-level audit table (`Forced`, `Optional`, `Forbidden`) for `3457_Apc_T4_Fam` and `3732_Lkb1_T1`.
- `outputs/kptracer_14lineage_k2_summary.csv` — Complete summary across all 14 independent `k <= 2`-feasible KP-Tracer tumor lineages (plus primary-only `3457_Apc_T4` reference row).
- `outputs/*_tree_A_with_clade.nwk`, `outputs/*_tree_B_without_clade.nwk`, `outputs/*_spotlight_clade_leaves.txt` — Plain Newick alternative tree pairs and spotlight leaf lists.
- `outputs/*_complete_profiles.csv` — Derived complete-profile integer matrices (`CC BY 4.0`, Yang et al. *Cell* 2022) matching `fetch_and_prepare.py` byte-for-byte.
- `figures/kp-tracer-startle-cassiopeia-clade-ambiguity-hero.png` — Two-panel comparison graphic (`3457_Apc_T4_Fam` `Tree A` vs. `Tree B`).
- `DATA_PROVENANCE.md` — Upstream accessions, licensing, software commits, and filtering protocol.

## Documentation Links

- Quickstart: https://lixiviant.ai/docs/quickstart/
- Phylogenetics module: https://lixiviant.ai/docs/modules/phylogenetics/
- Strict single-gain lineage check (`phylo.lineage.strict.raw`): https://lixiviant.ai/docs/modules/phylogenetics/lineage-strict-raw/
- Statistical scar lineage audit (`phylo.scar.statistical.raw`): https://lixiviant.ai/docs/modules/phylogenetics/scar-statistical-raw/
- Cassette lineage audit (`phylo.cassette.raw`): https://lixiviant.ai/docs/modules/phylogenetics/cassette-raw/
- Metastasis route audit (`phylo.migration.raw`): https://lixiviant.ai/docs/modules/phylogenetics/migration-raw/
