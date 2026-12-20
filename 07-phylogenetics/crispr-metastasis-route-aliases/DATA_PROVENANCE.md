# Data Provenance — CRISPR Metastasis Route Aliases (`GSE161363`)

## Primary Biological Dataset & License

- **Publication:** Quinn, J. J., Jones, M. G., Okimoto, R. A., Nanjo, S., Chan, M. M., Yosef, N., Bivona, T. G., & Weissman, J. S. (2021). Single-cell lineages reveal the rates, routes, and drivers of metastasis in cancer xenografts. *Science*, 371(6532), eabc1944. https://doi.org/10.1126/science.abc1944
- **NCBI GEO Series:** [`GSE161363`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363) (`GSM4905334`–`GSM4905342`; Open Access)
- **Zenodo Companion Archive:** Record [`4243162`](https://zenodo.org/records/4243162) (`https://doi.org/10.5281/zenodo.4243162`; License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
- **Redistribution Policy:** Zero raw NCBI GEO tarballs, raw character matrices, or raw tree archives are redistributed in this repository. All 14 upstream file URLs, byte sizes, and SHA-256 digests are recorded in `inputs/gse161363_upstream_accessions.json` and `sha256_manifest.json`; only sanitized derived CSV/JSON summaries and standalone stdlib verification scripts are shipped here.

## Upstream Files & SHA-256 Checksums

| Accession | Upstream File | Bytes | SHA-256 (prefix) |
| :--- | :--- | ---: | :--- |
| `GSM4905334` | `GSM4905334_character_matrices_5k.tar.gz` | 762,881 | `8db553274f6f` |
| `GSM4905334` | `GSM4905334_trees_5k.tar.gz` | 2,818,293 | `c99a02449c2f` |
| `GSM4905335` | `GSM4905335_meta.5k.tsv.gz` | 819,458 | `9246fabe8ef1` |
| `GSM4905336` | `GSM4905336_character_matrices_30k.tar.gz` | 266,530 | `57c5e0d8d1bb` |
| `GSM4905336` | `GSM4905336_trees_30k.tar.gz` | 299,521 | `1bf50b5ff3b0` |
| `GSM4905337` | `GSM4905337_meta.30k.tsv.gz` | 247,747 | `f3fd20f4934d` |
| `GSM4905338` | `GSM4905338_character_matrices_10k.tar.gz` | 34,688 | `326b80f5bdfb` |
| `GSM4905338` | `GSM4905338_trees_10k.tar.gz` | 44,772 | `6159caca06b9` |
| `GSM4905339` | `GSM4905339_meta.10k.tsv.gz` | 37,348 | `06a885299fd5` |
| `GSM4905340` | `GSM4905340_character_matrices_100k.tar.gz` | 81,447 | `2e752d5f8133` |
| `GSM4905340` | `GSM4905340_trees_100k.tar.gz` | 53,421 | `a6dcb352d8af` |
| `GSM4905341` | `GSM4905341_meta.100k.tsv.gz` | 60,284 | `9e6c81873dcf` |
| `GSM4905342` | `GSM4905342_meta.LM0.tsv.gz` | 42,793 | `4236c979bd6a` |
| `Zenodo:4243162` | `MetastasisTracing-master.zip` | 7,836,785 | `a8500ead491b` |

*(Full 64-character SHA-256 hashes and direct HTTPS download URLs appear in `inputs/gse161363_upstream_accessions.json`.)*

## Cohort Universe, Contraction & Eligibility

- **Total published Cassiopeia trees (4 mice):** `116` trees (`106` multi-organ clones; `24` multi-organ clones exceed `phylo.migration`'s `128`-clade lossless monochrome-contraction bound; `30k` has `0` within bound; `10k` has `8` audited separately in `results/gse161363_migration_10k.csv`).
- **Primary `5k + 100k` scope:** **`74` eligible multi-organ clones** (`59` from `5k` under `Sample2` 4-site grouping `LL/Liv/M/RL`; `15` from `100k` under `sampleID` 6-site dissection `LL/MS/SE/NW/SW/NE`; `20` to `510` raw cells, `2` to `119` contracted monochrome clades).
- **Anatomical sensitivity (`6`-site `sampleID` on `5k`):** Six focal `5k` clones (`m5k_lg70`, `m5k_lg83`, `m5k_lg84`, `m5k_lg95`, `m5k_lg97`, `m5k_lg99`) were additionally audited with `M` split into `M1`/`M2` and `RL` split into `RE`/`RW` (`results/gse161363_migration_5k_6site_sensitivity.csv`).
- **Unsampled-primary cost convention:** Whenever a clone's sampled leaves include zero primary left lung (`LL`) cells (`20` of `74` primary clones, e.g., `m100k_lg16` and `m5k_lg47`), `L* = tree_migration_edges_L_star + 1` accounts for the unobserved seeding departure from `LL`. All `82/82` audited clones (`74` primary + `8` `10k`) satisfy `tree_migration_edges_L_star <= fitch_anchored_LL_L_star`.

## Live Lixiviant Workflows & Upstream Tool Versions

- **`phylo.migration`** (`https://lixiviant.ai/docs/modules/phylogenetics/migration/`): Raw Newick monochrome-subtree contraction migration parsimony (`<= 5,000` raw cells -> `<= 128` clades, `2..12` organs, primary site `LL`, `budget_delta` `0` and `1`).
- **`phylo.lineage.scar`** (`https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/`): Empirical-prior CRISPR scar clade-interval audit (`alpha = 0.05`, `min_clade_size = 2`) across all `74` raw Cas9 character matrices (`results/gse161363_scar_audit_all.csv`) plus synthetic positive/null scar controls (`results/synthetic_scar_controls.json`).
- **Upstream Baseline Software Verified (`results/upstream_tools_currency.json`):**
  - `pycea` (`pycea-lineage`) v0.4.0 (`https://github.com/YosefLab/pycea`, `https://pypi.org/project/pycea-lineage/`) — `pycea.tl.fitch_count` run live against exact unanchored and `LL`-anchored Sankoff parsimony (`results/pycea_0_4_0_fitchcount_verification.json`).
  - `Cassiopeia` (`cassiopeia-lineage`) v3.0.0 (`https://github.com/YosefLab/Cassiopeia`, `https://pypi.org/project/cassiopeia-lineage/`).
  - `MACHINA` Bioconda release commit `ac71282ffe` (`https://github.com/raphael-group/machina`).
  - `Startle` v1.1.0 (`https://github.com/raphael-group/startle`).

## Crossref-Verified Citations (`results/citations_verified.json`)

All 7 cited primary references (Quinn 2021, Jones 2020, El-Kebir 2018, Fitch 1971, Hartigan 1973, Sankoff 1975, Sashittal 2023) have Crossref-verified DOIs and author metadata in `results/citations_verified.json`.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/
- **Lixiviant Workflows:**
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `pycea` (`pycea-lineage`) v0.4.0 (`https://github.com/YosefLab/pycea`, `https://pypi.org/project/pycea-lineage/`), `Cassiopeia` (`cassiopeia-lineage`) v3.0.0 (`https://github.com/YosefLab/Cassiopeia`, `https://pypi.org/project/cassiopeia-lineage/`), `MACHINA` `ac71282ffe` (`https://github.com/raphael-group/machina`), `Startle` v1.1.0 (`https://github.com/raphael-group/startle`)
- **Primary Dataset & License:** Quinn et al. (*Science*, 2021), `GSE161363` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363`, `GSM4905334`–`GSM4905342`; Zenodo `4243162` `https://zenodo.org/records/4243162`, DOI `https://doi.org/10.1126/science.abc1944` and `https://doi.org/10.5281/zenodo.4243162`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
