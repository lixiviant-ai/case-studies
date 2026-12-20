# Data Provenance & Licensing

This repository folder redistributes **no third-party sequence alignments or raw gene-tree archives**. All empirical analyses fetch open-license public data directly from the upstream archive via `fetch_public_data.sh`.

## Primary Public Dataset

* **Publication:** Edelman, N. B., Frandsen, P. B., Miyagi, M., Clavijo, B., Davey, J., Dikow, R. B., García-Accinelli, G., Van Belleghem, S. M., Patterson, N., Neafsey, D. E., Challis, R., Kumar, S., Moreira, G. R. P., Salazar, C., Chouteau, M., Counterman, B. A., Papa, R., Blaxter, M., Reed, R. D., Dasmahapatra, K. K., Kronforst, M., Joron, M., Jiggins, C. D., McMillan, W. O., Di Palma, F., Blumberg, A. J., Wakeley, J., Jaffe, D., & Mallet, J. (2019). *Genomic architecture and introgression shape a butterfly radiation.* **Science**, 366(6465), 594–599. https://doi.org/10.1126/science.aaw2090
* **Upstream Archive:** Dryad Digital Repository `https://doi.org/10.5061/dryad.b7bj832`, mirrored at Zenodo record `5039535` (`https://zenodo.org/records/5039535`).
* **License:** Creative Commons Zero v1.0 Universal (`CC0-1.0`, Public Domain Dedication — `https://creativecommons.org/publicdomain/zero/1.0/`).
* **Audit & Verification Date:** 2026-12-20 (original archive checksums pinned 2026-12-14 and re-verified byte-identical).

## Pinned Checksums — Upstream Archives (Not Redistributed)

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `melpomene_phyloNetFastas.tar.gz` | 13,588,172 | `c56f2e98a66ff6525fd9e1941e912d290e4574cedad94469db3d370885032af8` |
| `melpomeneClade.50KBSliding.allTrees.nwk.tsv` | 3,689,345 | `739c10c3ffc23427faf89958b1241341f771d74b2e39813e15b2705b19361a84` |

Sanitized summary tables in `summary_tables/` are checksum-pinned in `summary_tables/sha256_manifest.json` and automatically verified by `python3 verify_hybrid_alias.py`.

## Open-Source Baseline & Reference Software

* **`HyDe`** (`phyde==1.0.2`, MIT License — `https://github.com/pblischak/HyDe`, `https://pypi.org/project/phyde/`) — Blischak, P. D., Chifman, J., Wolfe, A. D., & Kubatko, L. S. (2018). *Systematic Biology*, 67(5), 821–829. https://doi.org/10.1093/sysbio/syy023
* **`Squirrel`** (`physquirrel==2.0.1`, MIT License — `https://github.com/nholtgrefe/squirrel`, `https://pypi.org/project/physquirrel/`) — Holtgrefe, N., Huber, K. T., van Iersel, L., Jones, M., Martin, S., & Moulton, V. (2025). *Molecular Biology and Evolution*, 42(4), msaf067. https://doi.org/10.1093/molbev/msaf067
* **`PhyloNetworks.jl` v1.5.0 / `SNaQ.jl` v1.2.1** (GPL-3.0 — `https://github.com/JuliaPhylo/PhyloNetworks.jl`, `https://github.com/JuliaPhylo/SNaQ.jl`) — Solís-Lemus, C., & Ané, C. (2016). *PLOS Genetics*, 12(3), e1005896. https://doi.org/10.1371/journal.pgen.1005896; Solís-Lemus, C., Bastide, P., & Ané, C. (2017). *Molecular Biology and Evolution*, 34(12), 3292–3298. https://doi.org/10.1093/molbev/msx235
* **`PhyloNet` v3.8.5** (GPL-3.0 — `https://github.com/NakhlehLab/PhyloNet`) — Wen, D., Yu, Y., Zhu, J., & Nakhleh, L. (2018). *Systematic Biology*, 67(4), 735–740. https://doi.org/10.1093/sysbio/syy015
* **`MSCquartets` v3.3 (`NANUQ`)** (MIT License — `https://cran.r-project.org/package=MSCquartets`) — Allman, E. S., Baños, H., & Rhodes, J. A. (2019). *Algorithms for Molecular Biology*, 14(1), 24. https://doi.org/10.1186/s13015-019-0159-2; Baños, H. (2019). *Bulletin of Mathematical Biology*, 81(2), 494–534. https://doi.org/10.1007/s11538-018-0485-4; Allman, E. S., Baños, H., Garrote-Lopez, M., & Rhodes, J. A. (2024). *Bulletin of Mathematical Biology*, 86(9), 110. https://doi.org/10.1007/s11538-024-01339-4
* **Patterson ABBA–BABA block-jackknife** — Patterson, N., Moorjani, P., Luo, Y., Mallick, S., Rohland, N., Zhan, Y., Genschoreck, T., Webster, T., & Reich, D. (2012). *Genetics*, 192(3), 1065–1093. https://doi.org/10.1534/genetics.112.145037
* **Biopython** (`1.88`, BSD-3-Clause — `https://biopython.org/`), **NumPy** (BSD-3-Clause — `https://numpy.org/`), and **Matplotlib** (PSF-based — `https://matplotlib.org/`) for FASTA/Newick parsing, block-jackknife calculations, and dark-plate figure rendering.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.network.trees`: https://lixiviant.ai/docs/modules/phylogenetics/network-trees/
  - `phylo.msc.audit`: https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/
  - `phylo.network.dna`: https://lixiviant.ai/docs/modules/phylogenetics/network-dna/
- **Upstream Baseline Tools:** `HyDe` v1.0.2 (`https://github.com/pblischak/HyDe`), `Squirrel` v2.0.1 (`https://github.com/nholtgrefe/squirrel`), `PhyloNetworks.jl` v1.5.0 / `SNaQ.jl` v1.2.1 (`https://github.com/JuliaPhylo/SNaQ.jl`), `PhyloNet` v3.8.5 (`https://github.com/NakhlehLab/PhyloNet`), `MSCquartets` v3.3 (`https://cran.r-project.org/package=MSCquartets`)
- **Primary Dataset & License:** Edelman et al. (2019), Dryad `10.5061/dryad.b7bj832` / Zenodo `5039535` (`https://zenodo.org/records/5039535`, DOI `https://doi.org/10.1126/science.aaw2090`, `CC0-1.0` `https://creativecommons.org/publicdomain/zero/1.0/`)
