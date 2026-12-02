# Dataset provenance

Replogle, J. M. et al. *Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq*. Cell 185, 2559–2575.e28 (2022). The RPE1 screen used a dual-sgRNA CRISPRi library. [Original article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)

Lederer, Alex R., and Gioele La Manno. *Statistical inference with a manifold-constrained RNA velocity model uncovers cell cycle speed modulations*. Zenodo record 12517650, v1, 29 July 2024. The deposit credits the Replogle screen. This study used the processed medium gene set. [Archive record](https://zenodo.org/records/12517650) · [Download the exact file](https://zenodo.org/records/12517650/files/Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz?download=1)

| File | Bytes | Digest |
| --- | ---: | --- |
| `Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz` | 72,192,984 | MD5 `82e81c6f724956c75207baccf4647dac` |
| Same gzip archive | 72,192,984 | SHA-256 `b57b033362729d1519e8bc75132054a423821e69360ba062dd53edc40e23da20` |
| Decompressed H5AD (`screen.h5ad` in the request) | 473,263,093 | SHA-256 `01e32f0397df72279b6a5798e2683b29e8f2e2d9d3afed134834283deb0ab4f4` |

Retrieved and verified 1 December 2026. The published article and Zenodo record specify Creative Commons Attribution 4.0 International, which permits commercial reuse with attribution. The H5AD stays at Zenodo. We decompressed it, selected three annotated groups, tabulated their cells and calculated new descriptive contrasts. The table and chart are new summaries. [License](https://creativecommons.org/licenses/by/4.0/)

The public workflow examples use `mapping.json` and either `request-include.json` or `request-exclude.json` from this folder. The logical role for either request file is `request.json`. Both use the same unmodified H5AD.
