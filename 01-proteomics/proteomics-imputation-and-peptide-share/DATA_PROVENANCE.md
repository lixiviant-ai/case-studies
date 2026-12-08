# Data Provenance & Licensing

All input datasets used in this case study are public, peer-reviewed, open-access releases analyzed directly from un-imputed vendor exports.

## 1. HYE124 Triple-Proteome LFQ Benchmark (Van Puyvelde et al., 2022)

- **Publication:** Van Puyvelde, B. et al. A comprehensive LFQ benchmark dataset on modern day acquisition strategies in proteomics. *Scientific Data* **9**, 126 (2022). https://doi.org/10.1038/s41597-022-01216-6
- **Primary Repository:** PRIDE `PXD028735`
- **Public Mirror Used:** Zenodo record `24418695` (`maxquant_dda_qexactive.zip`), https://doi.org/10.5281/zenodo.24418695
- **License:** CC0 (source benchmark data) / Apache-2.0 (Zenodo mirror package)
- **Files Used:**
  - `maxquant_dda_qexactive/proteinGroups.txt` (6,896 rows; 442 excluded reverse/contaminant/site-only; 6,454 retained; 13,628 of 38,724 LFQ cells missing = 35.2%)
  - `maxquant_dda_qexactive/peptides.txt` (46,560 peptide rows across Condition A Samples 01–03 and Condition B Samples 01–03)
  - `maxquant_dda_qexactive/p34486_Proteobench_TripleProteome_20240614.fasta`
- **Experimental Ground Truth:** Condition A vs. Condition B (3 vs. 3 Q-Exactive DDA injection replicates) with fixed mixing ratios: Human 1:1 (true log₂FC = 0.0), Yeast 2:1 (true log₂FC = −1.0), *Escherichia coli* 1:4 (true log₂FC = +2.0).

## 2. Human Cutaneous Squamous Cell Carcinoma Clinical Cohort (Föll et al., 2018)

- **Publication:** Föll, M. C. et al. Identification of tissue damage, extracellular matrix remodeling and bacterial challenge as common mechanisms associated with high-risk cutaneous squamous cell carcinomas. *Matrix Biology* **66**, 1–21 (2018). https://doi.org/10.1016/j.matbio.2017.11.004
- **Public Release Used:** Zenodo record `17177151` (Galaxy Training Network MaxQuant/MSstats label-free clinical release), https://doi.org/10.5281/zenodo.17177151
- **License:** CC BY 4.0
- **Files Used:**
  - `MaxQuant Protein Groups.tabular` (saved locally as `foll_MaxQuant_Protein_Groups.tabular`; 2,512 rows; 110 excluded reverse/contaminant/site-only; 2,402 retained human protein groups across 19 independent human donors: 13 `metast_cSCC` vs. 6 `RDEB_cSCC`; 13,494 of 45,638 intensity cells missing = 29.6%)
  - `input_annotation_file.tabular` (sample-to-condition cohort mapping)

## 3. Reactome Human Pathways GMT

- **Publication:** Milacic, M. et al. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research* **52**, D672–D678 (2024). https://doi.org/10.1093/nar/gkad1025
- **Source:** Reactome official GMT distribution (`https://reactome.org/download/current/ReactomePathways.gmt.zip`)
- **License:** CC0 (Public Domain Dedication)
- **Usage:** Filtered to canonical human pathways with raw gene-set size between 10 and 500 genes overlapping the Föll et al. (2018) measured human protein universe (1,630 active pathways tested at 5% Benjamini–Hochberg FDR).
