# Data Provenance & Licensing

This repository folder redistributes **no third-party sequence alignments or gene-tree archives**. All empirical analyses fetch open-license public data directly from the upstream archive via `fetch_public_data.sh`.

## Primary Public Dataset

* **Publication:** Edelman, N. B., Frandsen, P. B., Miyagi, M., Clavijo, B., Davey, J., Dikow, R. B., García-Accinelli, G., Van Belleghem, S. M., Patterson, N., Neafsey, D. E., Challis, R., Kumar, S., Moreira, G. R. P., Salazar, C., Chouteau, M., Counterman, B. A., Papa, R., Blaxter, M., Reed, R. D., Dasmahapatra, K. K., Kronforst, M., Joron, M., Jiggins, C. D., McMillan, W. O., Di Palma, F., Blumberg, A. J., Wakeley, J., Jaffe, D., & Mallet, J. (2019). *Genomic architecture and introgression shape a butterfly radiation.* **Science**, 366(6465), 594–599. https://doi.org/10.1126/science.aaw2090
* **Upstream Archive:** Dryad Digital Repository `https://doi.org/10.5061/dryad.b7bj832`, mirrored at Zenodo record `5039535` (`https://zenodo.org/records/5039535`).
* **License:** Creative Commons Zero v1.0 Universal (`CC0-1.0`, Public Domain Dedication).
* **Retrieval Date:** 2026-12-14.

## Pinned Checksums

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `melpomene_phyloNetFastas.tar.gz` | 13,588,172 | `c56f2e98a66ff6525fd9e1941e912d290e4574cedad94469db3d370885032af8` |
| `melpomeneClade.50KBSliding.allTrees.nwk.tsv` | 3,689,345 | `739c10c3ffc23427faf89958b1241341f771d74b2e39813e15b2705b19361a84` |

## Open-Source Baseline Software

* **HyDe** (`phyde==1.0.2`, MIT License) — Blischak, P. D., Chifman, J., Wolfe, A. D., & Kubatko, L. S. (2018). *Systematic Biology*, 67(5), 821–829. https://doi.org/10.1093/sysbio/syy023
* **Squirrel** (`physquirrel==2.0.1`, MIT License) — Holtgrefe, N., Huber, K. T., van Iersel, L., Jones, M., Martin, S., & Moulton, V. (2025). *Molecular Biology and Evolution*, 42(4), msaf067. https://doi.org/10.1093/molbev/msaf067
* **Biopython** (`1.88`, BSD-3-Clause) and **NumPy** (BSD-3-Clause) for FASTA/Newick parsing and leave-one-locus-out Patterson ABBA–BABA block-jackknife calculations.
