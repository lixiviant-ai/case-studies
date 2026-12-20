# Data Provenance & Licensing

All input datasets used in this case study are public, peer-reviewed, open-access releases analyzed directly from un-imputed vendor exports. Complete primary-input and sanitized-output SHA-256 digests are recorded in `sha256_manifest.json`.

## 1. HYE124 Triple-Proteome LFQ Benchmark (Navarro et al., 2016; Van Puyvelde et al., 2022)

- **Design Publication:** Navarro, P. et al. A multicenter study benchmarks software tools for label-free proteome quantification. *Nature Biotechnology* **34**, 1130–1136 (2016). https://doi.org/10.1038/nbt.3685
- **Benchmark Export Publication:** Van Puyvelde, B. et al. A comprehensive LFQ benchmark dataset on modern day acquisition strategies in proteomics. *Scientific Data* **9**, 126 (2022). https://doi.org/10.1038/s41597-022-01216-6
- **Primary Repository:** PRIDE [`PXD028735`](https://www.ebi.ac.uk/pride/archive/projects/PXD028735)
- **Public Mirror Used:** Zenodo record `24418695` (`maxquant_dda_qexactive.zip`), https://doi.org/10.5281/zenodo.24418695
- **License:** [CC0](https://creativecommons.org/publicdomain/zero/1.0/) (source benchmark data) / [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0) (Zenodo mirror package)
- **Files Used (not redistributed in this repository; download from Zenodo 24418695):**
  - `maxquant_dda_qexactive/proteinGroups.txt` (8,788,837 bytes; SHA-256 `a97f61e473b66cc7915cfcd8ff2d4b6ec20e90aaf2d8274fb8aa2cbf65db91f8`; 6,896 rows; 442 excluded reverse/contaminant/site-only; 6,454 retained; 4,657 non-zero; 13,628 of 38,724 LFQ cells missing = 35.2%; 4,552 filtered rows with 2,426 missing cells across 1,074 partial rows)
  - `maxquant_dda_qexactive/peptides.txt` (22,783,700 bytes; SHA-256 `7f7478aa0652ca5d6fbc352d0be2a3be415893813474aaed14bc6a2d2593d1f2`; 46,560 peptide rows across Condition A Samples 01–03 and Condition B Samples 01–03)
  - `maxquant_dda_qexactive/p34486_Proteobench_TripleProteome_20240614.fasta` (16,920,220 bytes; SHA-256 `78fe8f25c251ea82ac0cc94660a457c8449da0f1def4f4bee69b858086bdf7d1`)
- **Experimental Ground Truth:** Condition A vs. Condition B (3 vs. 3 Q-Exactive DDA injection replicates) with fixed mixing ratios: Human 1:1 (true log₂FC = 0.0), Yeast 2:1 (true log₂FC = −1.0), *Escherichia coli* 1:4 (true log₂FC = +2.0).

## 2. Human Cutaneous Squamous Cell Carcinoma Clinical Cohort (Föll et al., 2018)

- **Publication:** Föll, M. C. et al. Identification of tissue damage, extracellular matrix remodeling and bacterial challenge as common mechanisms associated with high-risk cutaneous squamous cell carcinomas. *Matrix Biology* **66**, 1–21 (2018). https://doi.org/10.1016/j.matbio.2017.11.004
- **Public Release Used:** Zenodo record `17177151` (Galaxy Training Network MaxQuant/MSstats label-free clinical release), https://doi.org/10.5281/zenodo.17177151
- **License:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Files Used (not redistributed in this repository; download from Zenodo 17177151):**
  - `MaxQuant Protein Groups.tabular` (saved locally as `foll_MaxQuant_Protein_Groups.tabular`; 5,684,577 bytes; SHA-256 `42baa724297e2d98f4afef9deda3a8004984e5cadee34ba3f7aca61095800f5b`; 2,512 rows; 110 excluded reverse/contaminant/site-only; 2,402 retained; 2,351 non-zero; 13,494 of 45,638 intensity cells missing = 29.6% across 19 independent human donors: 13 `metast_cSCC` vs. 6 `RDEB_cSCC`; 2,257 filtered rows with 10,846 missing cells and 129 multi-gene protein groups)
  - `input_annotation_file.tabular` (775 bytes; SHA-256 `f7be76a5c57a07b45c9dcd10be9c308d40e8324af29208ac4f6cd8961d7d9f58`; sample-to-condition cohort mapping)

## 3. Reactome Human Pathways GMT (Release 99)

- **Publication:** Milacic, M. et al. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research* **52**, D672–D678 (2024). https://doi.org/10.1093/nar/gkad1025
- **Source:** Reactome official GMT distribution, Release 99 (`https://reactome.org/download/current/ReactomePathways.gmt.zip`, documented at https://reactome.org/download-data; archive SHA-256 `417d34232f689fbfcd9c6f292eaf4acc6d4b3c94da1151652fbb33a4024f4c36`; extracted `ReactomePathways.gmt` 1,048,701 bytes, 2,888 pathways, SHA-256 `f017ebad3ddbf801b5abba06cb16b7339120415022332d0581c108ec90cac31b`)
- **License:** [CC0](https://creativecommons.org/publicdomain/zero/1.0/) (Public Domain Dedication)
- **Usage:** Filtered to canonical human pathways with raw gene-set size between 10 and 500 genes overlapping the Föll et al. (2018) measured human protein universe (1,638 active pathways over 2,257 primary genes in `functional.ora_batch.launch_v2`; 1,645 active pathways over the expanded 2,393-gene candidate universe across 129 multi-gene protein groups in `functional.audit-enrichment`).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/proteomics-imputation-and-peptide-share/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/01-proteomics/proteomics-imputation-and-peptide-share
- **Lixiviant Platform & MCP:** [Workflow Catalog](https://lixiviant.ai/workflows) · [MCP Integration](https://lixiviant.ai/mcp) · [MCP Docs](https://lixiviant.ai/docs/mcp/) · [Quickstart](https://lixiviant.ai/docs/quickstart/)
- **Lixiviant Workflows:**
  - `proteomics.raw-protein-table.v2`: https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/
  - `proteomics.audit-quantification.v1`: https://lixiviant.ai/docs/modules/proteomics/audit-quantification/
  - `proteomics.mnar-sign-test.v1`: https://lixiviant.ai/docs/modules/proteomics/mnar-sign-test/
  - `functional.ora_batch.launch_v2`: https://lixiviant.ai/docs/modules/functional/ora-batch/
  - `functional.audit-enrichment`: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
- **Upstream Baseline Tools:** `limma` 4.0.1 (https://bioconductor.org/packages/release/bioc/html/limma.html), `MSstats` 4.22.0 (https://bioconductor.org/packages/release/bioc/html/MSstats.html), `msqrob2` 1.22.0 (https://bioconductor.org/packages/release/bioc/html/msqrob2.html), `DEP` 4.0.0 (https://bioconductor.org/packages/release/bioc/html/DEP.html), `Perseus` 3.0.x (https://maxquant.net/perseus/), `MaxQuant` (https://maxquant.net/maxquant/), `DIA-NN` 2.7.0 (https://github.com/vdemichev/DiaNN/releases), `FragPipe` 25.0 (https://github.com/Nesvilab/FragPipe/releases)
- **Primary Datasets & Licenses:** HYE124 (Navarro et al., *Nature Biotechnology* 2016, https://doi.org/10.1038/nbt.3685; Van Puyvelde et al., *Scientific Data* 2022, https://doi.org/10.1038/s41597-022-01216-6; PRIDE `PXD028735` https://www.ebi.ac.uk/pride/archive/projects/PXD028735; Zenodo `24418695` https://doi.org/10.5281/zenodo.24418695; CC0 https://creativecommons.org/publicdomain/zero/1.0/ / Apache-2.0 https://www.apache.org/licenses/LICENSE-2.0); Föll et al. (*Matrix Biology* 2018, https://doi.org/10.1016/j.matbio.2017.11.004; Zenodo `17177151` https://doi.org/10.5281/zenodo.17177151; CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 99 (Milacic et al., *Nucleic Acids Research* 2024, https://doi.org/10.1093/nar/gkad1025; https://reactome.org/download-data; CC0 https://creativecommons.org/publicdomain/zero/1.0/)
