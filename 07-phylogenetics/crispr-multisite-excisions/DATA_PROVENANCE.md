# Data Provenance & Attribution

## Primary Public Dataset

- **Study:** Yang, D., Jones, M. G., Naranjo, S., Rideout, W. M., Min, K. H. (J.), Ho, R., Wu, W., Replogle, J. M., Page, J. L., Quinn, J. J., Horns, F., Qiu, X., Chen, M. Z., Freed-Pastor, W. A., Jacks, T., & Weissman, J. S. (2022). *Lineage tracing reveals the phylodynamics, plasticity, and paths of tumor evolution.* **Cell**, 185(11), 1905–1923.e25. https://doi.org/10.1016/j.cell.2022.04.015
- **Accessions:**
  - Zenodo: `5847462` (https://zenodo.org/records/5847462)
  - NCBI GEO: `GSE191015` / BioProject `PRJNA790051`
- **License:** Creative Commons Attribution 4.0 International (`CC BY 4.0`, https://creativecommons.org/licenses/by/4.0/).
- **Organism / Privacy Scope:** *Mus musculus* (*Kras*;*Trp53* lung adenocarcinoma model); zero human-subject or clinical PII.

## Upstream File & Cryptographic Checksums

Raw upstream archives are **not** mirrored in this repository. `run_baseline_cassiopeia_startle.py` downloads `KPTracer-Data.tar.gz` directly from Zenodo record `5847462` and verifies the extracted allele table before running:

| Upstream File | Source URL | Verified SHA-256 | Verified MD5 |
|---|---|---|---|
| `KPTracer-Data.tar.gz` (Zenodo `5847462`) | `https://zenodo.org/records/5847462/files/KPTracer-Data.tar.gz?download=1` | `cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97` | `353d18a618f60e975089f2d278acaa88` |
| `KPTracer-Data/KPTracer.alleleTable.FINAL.txt` | Extracted from `KPTracer-Data.tar.gz` | `45c1f3601bc17516f395eddea734f79879236ab33f75b2e1b4e3352799b7401b` | `92d610654ae319f8c128612ce526e0b7` |

## Derived Excerpt Attribution

- `results/telling_subclone_example.csv` contains 8 verbatim `(cellBC, intBC)` rows (4 cells × 2 integration barcodes `GCCTTCAATTCCAA` and `TTTCGTCGCTCTTC`) from lung adenocarcinoma tumor `3505_Lkb1_T3` in `KPTracer.alleleTable.FINAL.txt`, reproduced under `CC BY 4.0` with full attribution to Yang et al. (2022) so `check_competing_histories.py` can verify the competing physical histories offline in under one second.

## Software Versions & Citations

- **Cassiopeia `2.1.0`** (`VanillaGreedySolver`, `MaxCutGreedySolver`, `NeighborJoiningSolver`): Jones, M. G., Khodaverdian, A., Quinn, J. J., Chan, M. M., Hussmann, J. A., Wang, R., Xu, C., Weissman, J. S., & Yosef, N. (2020). *Inference of single-cell phylogenies from lineage tracing data using Cassiopeia.* **Genome Biology**, 21(1), 92. https://doi.org/10.1186/s13059-020-02000-8
- **Startle `1.0`** (`small` exact star-homoplasy parsimony scorer & `large --unweighted` NNI search): Sashittal, P., Schmidt, H., Chan, M., & Raphael, B. J. (2023). *Startle: A star homoplasy approach for CRISPR-Cas9 lineage tracing.* **Cell Systems**, 14(12), 1113–1121.e9. https://doi.org/10.1016/j.cels.2023.11.005
- **LAML** (contextual reference for missing-data / silencing-aware maximum-likelihood inference): Chu, G., Mai, U., Schmidt, H., & Raphael, B. J. (2025). *Maximum likelihood inference of time-scaled cell lineage trees with mixed-type missing data using LAML.* **Genome Biology**, 26(1). https://doi.org/10.1186/s13059-025-03649-9
- **Lixiviant Cassette Audit:** `phylo.cassette.raw` (https://lixiviant.ai/docs/modules/phylogenetics/cassette-raw/), evaluated under cassette-level excision and dropout models at a 5% error threshold; contrasted against flattened site-independent auditing via `phylo.scar.statistical.raw` (https://lixiviant.ai/docs/modules/phylogenetics/scar-statistical-raw/).
- **Synthetic Recorder-Design Fixture:** `generate_synthetic_24cassette_benchmark.py` and `results/synthetic_24cassette_benchmark.tsv` are clearly labeled synthetic assay-design fixtures (not biological KP-Tracer measurements) illustrating a 12-cell × 24-cassette zero-homoplasy recorder with 50% spanning `r1–r2` excisions.
