# Data Provenance — KP-Tracer CRISPR Lineage Clade Ambiguity

## Primary Biological Dataset

- **Dataset:** KP-Tracer single-cell CRISPR-Cas9 lineage tracing in *Kras;Trp53*-driven mouse lung adenocarcinoma.
- **Primary Citation (Crossref-verified, 23 authors):** Yang, D., Jones, M. G., Naranjo, S., Rideout, W. M., Min, K. H. (J.), Ho, R., Wu, W., Replogle, J. M., Page, J. L., Quinn, J. J., Horns, F., Qiu, X., Chen, M. Z., Freed-Pastor, W. A., McGinnis, C. S., Patterson, D. M., Gartner, Z. J., Chow, E. D., Bivona, T. G., Chan, M. M., Yosef, N., Jacks, T., & Weissman, J. S. (2022). Lineage tracing reveals the phylodynamics, plasticity, and paths of tumor evolution. *Cell*, 185(11), 1905–1923.e25. https://doi.org/10.1016/j.cell.2022.04.015
- **Accessions:** NCBI GEO `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015) · BioProject `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051) · Zenodo record `5847462` (https://zenodo.org/records/5847462, DOI https://doi.org/10.5281/zenodo.5847462).
- **License:** Creative Commons Attribution 4.0 International (`CC BY 4.0`, https://creativecommons.org/licenses/by/4.0/, verified directly on Zenodo record `5847462`). Model organism data (mouse); zero human-subject or clinical identifiers.
- **Upstream Archive Checksums (`KPTracer-Data.tar.gz`, 1,304,975,216 bytes):**
  - MD5: `353d18a618f60e975089f2d278acaa88`
  - SHA-256: `cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97`

## Pre-Declared Filtering, Layer Separation & Parity Protocol

1. **Strict `k = 1` screen across all 85 published matrices:** Every tumor character matrix (`trees/*_character_matrix.txt`, up to 1,461 unique profiles) was screened under strict single-gain, no-loss scarring (`k = 1`) via live `phylo.lineage.scar` (https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) and direct four-profile conflict enumeration (`kptracer_all85_k1_conflicts.csv`, `scar_audit_strict_k1_all85.csv`). All 85 of 85 full-cell KP-Tracer matrices (100%) fail `k = 1` with direct four-profile homoplasy conflicts (`76/77` runnable complete-profile matrices also fail; only `3464_Lkb1_T1`, which shrinks to 3 complete profiles, lacks a complete-data conflict while failing on its full matrix).
2. **Layer 1 — Complete-observation `k <= 2` parsimony audit:** Retaining all published target sites `M`, filtering to cells with zero missing entries (`-1`), and collapsing identical barcode vectors into unique allele profiles (`N` profiles × `M` sites, representative ID = lexicographically first cell barcode) partitions the 85 tumors (`kptracer_all85_inventory.csv`) into:
   - **9 matrices** with fewer than 4 unique complete profiles.
   - **61 matrices** with 4–100 unique complete profiles: **15** are `k <= 2`-feasible (`14` independent non-overlapping tumor lineages totaling 6,780 raw cells, 861 complete cells, and **177 unique profiles**, plus primary-only subset `3457_Apc_T4` of metastatic family `3457_Apc_T4_Fam`; all 15 rows sum to 196 profiles, and cohort totals exclude `3457_Apc_T4` to avoid double-counting) and **46** require `k >= 3`.
   - **5 matrices** with 101–150 unique complete profiles (all 5 require `k >= 3`, bringing total `k >= 3` matrices in 4–150 profiles to 51).
   - **10 matrices** exceeding 150 unique complete profiles (15 matrices exceed 100 profiles in total).
   - For strict parity, `Startle v1.1.0`, `Cassiopeia 3.0.0`/`2.1.0`, and Lixiviant were evaluated on the exact identical deduplicated complete-profile matrices.
3. **Layer 2 — Live empirical-prior clade intervals (`phylo.lineage.scar`, 3 to 1,024 rows, up to 8 MiB, Bonferroni FWER `<= 0.05`):** Executed across all runnable matrices in three distinct input views without merging denominators with Layer 1:
   - **Complete-profile matrices (77 runnable of 85):** `52/77` lock clades under conservative Laplace priors (`46/63` beyond the 14 `k <= 2` lineages) vs. `70/77` under Yang et al. supplied priors (`60/63` beyond the 14).
   - **Dropout-preserving unique-profile matrices (81 runnable of 85):** `73/81` Laplace vs. `80/81` supplied (`4` tumors exceed 1,024 unique profiles).
   - **Raw single-cell matrices with `-1` dropout (65 runnable of 85):** `64/65` Laplace (`0` errors; `20` tumors exceed 1,024 cells), plus `8/8` focal raw tumors under supplied priors.
   - **Controls (`scar_audit_controls_and_focals.json`):** Synthetic `12x18` positive control (`3/3` locked, 0 conflicts), `3732_Lkb1_T1` complete (`2/11` Laplace, `3/11` supplied, 0 conflicts), and column-permuted negative controls (`seed = 20261220`: `0/57`, `0/4`, `0/24` = 0.0% FP).

## Baseline Software Versions & Citations

- **`Startle v1.1.0` / HEAD:** C++17 source from `raphael-group/startle` (https://github.com/raphael-group/startle), commit `e247f346cd0e1fcfbc49df74b2a6533be2dd5915` (2025-01-29 HEAD, post-`v1.1.0`; no newer commits). Evaluated in `large` mode (`--unweighted --random-seed 42`, `--unweighted --random-seed 7`, and prior-weighted using Yang et al.'s `*_priors.pkl`), and cross-checked in `small` mode.
  - Citation: Sashittal, P., Schmidt, H., Chan, M., & Raphael, B. J. (2023). Startle: A star homoplasy approach for CRISPR-Cas9 lineage tracing. *Cell Systems*, 14(12), 1113–1121.e9. https://doi.org/10.1016/j.cels.2023.11.005
- **`Cassiopeia 3.0.0` & `2.1.0`:** Python package `cassiopeia-lineage` (https://github.com/YosefLab/Cassiopeia, https://pypi.org/project/cassiopeia-lineage/). Live `3.0.0` (released 2026-12-15; functional `TreeData` API; `MaxCutGreedySolver` removed) evaluated with `cas.solver.greedy` (unweighted and prior-weighted) and `cas.solver.nj` (`nonmissing_hamming`, `weighted_hamming`), matching `2.1.0` (commit `1ee5959eb9d3f8d4d26e2af5678234493bf54d6d`) `VanillaGreedySolver` with 0 clade symmetric difference on focal clones `3457_Apc_T4_Fam` and `3732_Lkb1_T1` and identical origin counts across all 15 audited clones (`cassiopeia_3_0_0_audit.csv`).
  - Citation: Jones, M. G., Khodaverdian, A., Quinn, J. J., Chan, M. M., Hussmann, J. A., Wang, R., Xu, C., Weissman, J. S., & Yosef, N. (2020). Inference of single-cell phylogenies from lineage tracing data using Cassiopeia. *Genome Biology*, 21(1), 92. https://doi.org/10.1186/s13059-020-02000-8

## Bundled Files & Redistribution Policy

Raw third-party KP-Tracer archives and raw character-matrix tables are **not** mirrored in this repository; `fetch_and_prepare.py` retrieves Zenodo `5847462` directly with SHA-256 verification. The two compact derived complete-profile tables (`outputs/3732_Lkb1_T1_complete_profiles.csv`, 15 × 29; `outputs/3457_Apc_T4_Fam_complete_profiles.csv`, 21 × 9) are included under `CC BY 4.0` attribution to Yang et al. (*Cell* 2022) so `verify_clade_tie.py` runs standalone in under 0.2 seconds; `fetch_and_prepare.py` verifies both byte-for-byte against the upstream Zenodo archive, and `sha256_manifest.json` pins SHA-256 digests for all 33 bundled public files.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
- **Upstream Baseline Tools:** `Startle` v1.1.0 / `e247f346` (https://github.com/raphael-group/startle), `Cassiopeia` 3.0.0 & 2.1.0 (https://github.com/YosefLab/Cassiopeia, https://pypi.org/project/cassiopeia-lineage/)
- **Primary Dataset & License:** Yang et al. (*Cell* 2022), `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015), `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051), Zenodo `5847462` (https://zenodo.org/records/5847462, DOI https://doi.org/10.1016/j.cell.2022.04.015, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
