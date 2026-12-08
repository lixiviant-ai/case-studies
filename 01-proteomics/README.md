# Proteomics case studies

Which protein groups survive the export filters, and how do missing measurements affect the comparison?

- [Label-free proteomics imputation flips pathways across RNG seeds and razor-peptide shares breach bounded-response limits](proteomics-imputation-and-peptide-share/): Across HYE124 DDA (`PXD028735`; 35.2% missing LFQ cells) and the 19-donor Föll et al. (2018) human cSCC cohort (`Zenodo 17177151`), 100 random seeds of Perseus imputation yield 424 seed-unstable HYE124 proteins and flip all 7 Reactome pathways reaching 5% BH FDR in cSCC (`0/7` invariant), while MaxQuant's razor rule assigns 89.5% of the `STAT5A`/`STAT5B` component to `STAT5A` outside bounded-response limits. Chained Lixiviant workflows certify `SAA1` with zero imputed cells and zero false 1:1 human calls. [Read the article](https://lixiviant.ai/analyses/proteomics-imputation-and-peptide-share/).

[Workflow documentation](https://lixiviant.ai/docs/modules/proteomics/)
