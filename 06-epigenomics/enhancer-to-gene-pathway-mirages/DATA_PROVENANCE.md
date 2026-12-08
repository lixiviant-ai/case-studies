# Data Provenance — Enhancer-to-Gene Pathway Mirages (K562 ENCODE-rE2G)

All biological observations in this companion directory derive exclusively from public, peer-reviewed genomic resources. No private, proprietary, or clinical data are included.

## 1. ENCODE-rE2G K562 CRISPRi Benchmark

* **File:** `EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz`
* **Source:** `EngreitzLab/CRISPR_comparison` (`resources/crispr_data/`), ENCODE Portal accession `ENCSR998YDI` (GRCh38).
* **Citation:** Gschwind, A. R., Mualim, K. S., Karbalayghareh, A., et al. An encyclopedia of human enhancer–gene regulatory interactions. *Nature* **657**, 179–190 (2026). doi:10.1038/s41586-026-10781-4.
* **Scope:** 10,356 physically tested K562 enhancer–gene pairs spanning 3,941 distinct physical enhancers and 2,113 expressed human genes (471 regulated, 9,885 non-regulated).
* **Zero-Leakage Handling:** All pre-perturbation files (`inputs/links.tsv`, `inputs/query_enhancers.tsv`, `inputs/universe.tsv`) were built strictly from pre-perturbation genomic coordinates, TSS distances, and unsupervised ABC scores without reading `Regulated`, `Significant`, `EffectSize`, or `pValueAdjusted`. CRISPRi outcomes appear solely in post-hoc evaluation columns of `results_sanitized/`.

## 2. Unsupervised K562 Activity-by-Contact (ABC) Scores

* **File:** `abc.scores.tsv.gz` (`screen == "gschwind"`)
* **Source:** `cthe4801/e2gscore` (`scores/baselines/abc.scores.tsv.gz`).
* **Citation:** Fulco, C. P., Nasser, J., Jones, T. R., et al. Activity-by-contact model of enhancer–promoter regulation from thousands of CRISPR perturbations. *Nature Genetics* **51**, 1664–1669 (2019). doi:10.1038/s41588-019-0538-0.
* **Coverage:** Matched 10,353 of 10,356 benchmark pairs (99.97%) on exact GRCh38 enhancer coordinates (`chrom`, `start`, `end`) and Ensembl gene ID (`measuredGeneEnsemblId`). Computed strictly from K562 chromatin accessibility, H3K27ac, and Hi-C contact frequency without CRISPRi training labels.

## 3. Reactome Release 98 Human Pathways

* **File:** `ReactomePathways.gmt` (Release 98, CC0 public domain).
* **Citation:** Milacic, M., Beavers, D., Conley, P., et al. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research* **52**, D672–D678 (2024). doi:10.1093/nar/gkad1025.
* **Universe Filtering:** 650 pathways containing 10 to 500 genes in the 2,113-gene K562 benchmark universe were used for genome-scale hypergeometric ORA; a 12-pathway diagnostic panel spanning the disputed pathways alongside hematopoietic and negative-control domains is included in `inputs/reactome_audit_family.gmt`.
