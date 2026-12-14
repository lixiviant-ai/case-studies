# Data Provenance — KP-Tracer CRISPR Lineage Clade Ambiguity

## Primary Biological Dataset

- **Dataset:** KP-Tracer single-cell CRISPR-Cas9 lineage tracing in *Kras;Trp53*-driven mouse lung adenocarcinoma.
- **Citation:** Yang, D., Jones, M. G., Naranjo, S., Rideout, W. M. III, Min, K. H., Ho, R., Wu, W., Replogle, J. M., Worth, J. L., Friedman, J. S., Weissman, J. S., Jacks, T., & Yosef, N. (2022). Lineage tracing reveals the phylodynamics, plasticity, and paths of tumor evolution. *Cell*, 185(11), 1905–1923.e25. https://doi.org/10.1016/j.cell.2022.04.015
- **Accessions:** NCBI GEO `GSE191015` · BioProject `PRJNA790051` · Zenodo record `5847462` (`https://zenodo.org/records/5847462`).
- **License:** Creative Commons Attribution 4.0 International (`CC BY 4.0`, verified directly on Zenodo record `5847462`). Model organism data (mouse); zero human-subject or clinical identifiers.
- **Upstream Archive Checksums (`KPTracer-Data.tar.gz`, 1,304,975,216 bytes):**
  - MD5: `353d18a618f60e975089f2d278acaa88`
  - SHA-256: `cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97`

## Pre-Declared Filtering & Parity Protocol

1. All 85 published tumor character matrices (`trees/*_character_matrix.txt`) were screened under a single complete-observation rule with zero site removal: retain every target site `M` as published, filter to cells with zero missing entries (`-1`), and collapse cells with identical barcode vectors into unique allele profiles (`N` profiles × `M` sites, representative ID = lexicographically first cell barcode).
2. Under strict single-gain, no-loss scarring (`k = 1`, audited via Lixiviant `phylo.lineage.strict.raw`), all 85 of 85 KP-Tracer clones contain direct four-profile homoplasy conflicts, confirming that at least `k = 2` independent origins per scar state are required.
3. Across all 85 complete-observation matrices under the declared irreversible per-state origin budget (`k <= 2`):
   - **15 matrices** are `k <= 2`-feasible (`14` independent non-overlapping tumor lineages, plus primary-only subset `3457_Apc_T4` of metastatic family `3457_Apc_T4_Fam`; aggregate totals exclude `3457_Apc_T4` to avoid double-counting).
   - **51 matrices** require `k >= 3` origins on at least one scar state.
   - **9 matrices** contain fewer than 4 unique complete profiles.
   - **10 matrices** exceed 100 unique complete profiles and were outside the fixed complete-data clade-audit size ceiling.
4. For strict parity, `Startle 1.0`, `Cassiopeia 2.1.0`, and Lixiviant were run on the **exact identical** deduplicated complete-profile matrices for all audited clones.

## Baseline Software Versions

- **`Startle 1.0`:** C++17 source from `raphael-group/startle`, commit `e247f346cd0e1fcfbc49df74b2a6533be2dd5915`. Evaluated in `large` mode (`--unweighted --random-seed 42`, `--unweighted --random-seed 7`, and prior-weighted using Yang et al.'s `*_priors.pkl`), and cross-checked in `small` mode (`--unweighted` and prior-weighted).
- **`Cassiopeia 2.1.0`:** Python package from `YosefLab/Cassiopeia`, commit `1ee5959eb9d3f8d4d26e2af5678234493bf54d6d`. Evaluated with `VanillaGreedySolver` (unweighted and prior-weighted with `*_priors.pkl`) and `MaxCutGreedySolver`.

## Bundled Files & Redistribution Policy

Raw third-party KP-Tracer archives and raw character-matrix tables are **not** mirrored in this repository; `fetch_and_prepare.py` retrieves Zenodo `5847462` directly with SHA-256 verification. The two compact derived complete-profile tables (`outputs/3732_Lkb1_T1_complete_profiles.csv`, 15 × 29; `outputs/3457_Apc_T4_Fam_complete_profiles.csv`, 21 × 9) are included under `CC BY 4.0` attribution to Yang et al. (*Cell* 2022) so `verify_clade_tie.py` runs standalone in under 50 ms; `fetch_and_prepare.py` verifies both byte-for-byte against the upstream Zenodo archive.
