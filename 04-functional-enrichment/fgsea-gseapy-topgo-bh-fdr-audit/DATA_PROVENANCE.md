# Data Provenance, Licenses, and Software Versions

Every input file in `inputs/` derives from openly licensed public resources with verified redistribution rights.

## Primary Biological Dataset

- **Study:** Himes, B. E., Jiang, X., Wagner, P., Hu, R., Wang, Q., Klanderman, B., Whitaker, R. M., Duan, Q., Lasky-Su, J., Nikolos, C., Jester, W., Johnson, M., Panettieri, R. A., Tantisira, K. G., Weiss, S. T., & Lu, Q. (2014). RNA-Seq Transcriptome Profiling Identifies *CRISPLD2* as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells. *PLoS ONE*, 9(6), e99625. `https://doi.org/10.1371/journal.pone.0099625`
- **Accession:** NCBI GEO `GSE52778` (distributed via Bioconductor `airway` SummarizedExperiment).
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0) for the `PLoS ONE` dataset; LGPL for the Bioconductor `airway` data package.
- **Differential Expression & Mapping Parity:** Paired `DESeq2` 1.52.0 (`~ cell + dex`, 16,139 tested Ensembl genes) mapped through Bioconductor 3.24 `org.Hs.eg.db` 3.24.6 (`EGSOURCEDATE: 2026-Oct22`) and restricted strictly to 1-to-1 Ensembl-to-HGNC symbols (`N = 13,837` ranked genes; 3,790 DEGs at `padj < 0.05`) so upstream identifier ambiguity studied in Part 1 (`/analyses/identifier-mapping-enrichment-flips/`) is held constant.

## Pathway and Ontology Libraries

- **MSigDB `2026.2.Hs` `C2:CP:PID` (NCI-Nature Pathway Interaction Database):**
  - Source: Broad Institute MSigDB release `2026.2.Hs` (`c2.cp.pid.v2026.2.Hs.symbols.gmt`).
  - License: Creative Commons Attribution 4.0 International (CC BY 4.0) per [MSigDB License Terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) (collections carrying ShareAlike or proprietary notices such as KEGG or BioCarta were explicitly excluded).
  - Primary references: Subramanian et al. (2005), *PNAS* 102(43):15545–15550 (`https://doi.org/10.1073/pnas.0506580102`); Schaefer et al. (2009), *Nucleic Acids Research* 37(suppl_1):D674–D679 (`https://doi.org/10.1093/nar/gkn653`).
  - Filtering: Complete collection restricted to standard GSEA size bounds `15 <= size <= 500` in the 13,837-gene tested universe (176 pathways).
- **Gene Ontology Cellular Component (`GO:CC`):**
  - Source: Bioconductor 3.24 `GO.db` 3.24.0 (`GOSOURCEDATE: 2026-10-19`) mapped via `org.Hs.eg.db` 3.24.6 (`12,326` GO:CC-annotated background genes; `3,583` DEGs at `padj < 0.05`).
  - License: Gene Ontology data is CC BY 4.0 (`https://geneontology.org/docs/go-citation-policy/`); Bioconductor annotation packages are Artistic-2.0.
  - Filtering: Complete `GO:CC` sub-ontology restricted to `10 <= size <= 200` genes in the annotated background (661 terms, 493 child-to-parent edges).

## Software Versions Used in Baseline Runs

- **Python:** 3.13.5 (`gseapy 1.3.2`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`).
- **R / Bioconductor:** R 4.6.2 (2026-10-29), Bioconductor 3.24 (`fgsea 1.40.0`, `topGO 2.66.0`, `GO.db 3.24.0`, `org.Hs.eg.db 3.24.6`).
- **Lixiviant Public Workflows:** [`functional.gsea-certified.v2`](https://lixiviant.ai/docs/modules/functional/gsea-certified/), [`functional.rotation-pathways.v1`](https://lixiviant.ai/docs/modules/functional/rotation-pathways/), and [`functional.ora_conditional_dag.launch_v2`](https://lixiviant.ai/docs/modules/functional/ora-conditional-dag/).

## Frozen Input SHA-256 Digests

| File (`inputs/`) | Size (bytes) | SHA-256 |
| :--- | ---: | :--- |
| `airway_1to1_ranked.tsv` | 1,087,331 | `5d7a3ee17833ee699e48cbcb94292aa7f08b35e2b0d81e8fb58cedc62542a2f8` |
| `c2.cp.pid.v2026.2.Hs.symbols.gmt` | 65,634 | `20a79b8b59c76a403c1158888f43255a0ef83a005b6c8db547ef90322673de9a` |
| `go_cc_10_200_edges.tsv` | 11,365 | `48ebd939e4a00a267294de8f4b8a738951caaa0c8766b571a503a9e782ea9af2` |
| `go_cc_10_200_terms.tsv` | 200,369 | `b6cda8eb3f524726ce9c6dd05620a1dd1c8f8c4ce5411b27cc1d17b44666a07a` |
| `go_cc_query_deg05.txt` | 26,125 | `6d1ae41bbf703799a0bdd3d8ee1848eb494775f3e6537de8f56516f323802397` |
| `go_cc_universe.txt` | 90,379 | `6243e2e6a9345c15908f4b22e33cadfe95b31df7bbc4a2bf2b4ed6c01bb07c4d` |
