# Data Provenance: Identifier Mapping Enrichment Flips

## 1. Expression Dataset

- **Study:** Blanca E. Himes et al. (2014), *"RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells"*, *PLoS ONE* 9(6): e99625 (DOI: https://doi.org/10.1371/journal.pone.0099625).
- **Accession:** GEO `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) · Bioconductor `airway` 1.34.0 (https://bioconductor.org/packages/airway/).
- **Paired Samples (8 runs across 4 human airway smooth muscle donor cell lines):**
  - `N61311`: `SRR1039508` (`untrt`), `SRR1039509` (`trt`)
  - `N052611`: `SRR1039512` (`untrt`), `SRR1039513` (`trt`)
  - `N080611`: `SRR1039516` (`untrt`), `SRR1039517` (`trt`)
  - `N061011`: `SRR1039520` (`untrt`), `SRR1039521` (`trt`)
- **License:** Creative Commons Attribution 4.0 (`CC BY 4.0`, https://creativecommons.org/licenses/by/4.0/).
- **Differential Expression Contrast:** Paired `DESeq2` 1.54.2 (`~ cell + dex`, pre-filtered to `rowSums(counts) >= 10`; Love et al., 2014, https://doi.org/10.1186/s13059-014-0550-8), yielding 16,139 tested Ensembl Gene IDs with zero `NA` adjusted p-values. Genes with `padj <= 0.05` are marked `selected = 1` in `inputs/query.tsv`.

## 2. Identifier Annotation Snapshot

- **Package:** Bioconductor 3.24 `org.Hs.eg.db` version `3.24.6` (`EGSOURCEDATE = 2026-Oct22`, alongside `AnnotationDbi` 1.76.1 and `clusterProfiler` 4.22.1; version currency verified 2026-12-20).
- **Source URL:** https://bioconductor.org/packages/3.24/data/annotation/src/contrib/org.Hs.eg.db_3.24.6.tar.gz
- **Tarball SHA-256:** `658d04f2927afe62d206317a5046518063c2be74b3764aa1ceb7b27c3240d77f`
- **License:** Artistic-2.0 (https://opensource.org/license/artistic-2-0).
- **Transformation:** `ENSEMBL` to `SYMBOL` mapping extracted without collapsing 1-to-many rows (`inputs/mapping.tsv`). Of 16,139 tested Ensembl genes, 13,919 map to at least one HGNC symbol (2,220 unmapped non-coding or retired Ensembl IDs dropped prior to enrichment). The canonical fixed background (`inputs/universe.tsv`, `N = 14,001`) is the sorted union of candidate HGNC symbols across the 13,919 mapped Ensembl genes. Among the 3,811 selected DEGs (`padj <= 0.05`), 3,790 map uniquely and 21 (0.55%) map to multiple symbols (20 two-way rows and 1 three-way row, zero candidate collisions, spanning 3,145,728 legal one-symbol-per-feature assignments across 64 lossless pathway-distinct worlds).

## 3. Pathway Catalogue (Frozen Release 98 + Live Release 99 Currency Check)

- **Frozen Database:** Reactome Human Pathways, Release 98 (`ReactomePathways.gmt.zip`, https://reactome.org/; Milacic et al., 2024, https://doi.org/10.1093/nar/gkad1025; Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223).
- **Source URL:** https://reactome.org/download/current/ReactomePathways.gmt.zip
- **Release 98 Digests:** Archive SHA-256 `6056fcd95dc8f09740c8bb64c2765bea1386ce91b9b19cd10bcd45d30451805c` · Raw `ReactomePathways.gmt` SHA-256 `a9feaa3ae9bbb746422cba77a669813de627fb15b7d7478b67c8d57020ec26ae`.
- **License:** Creative Commons Attribution 4.0 (`CC BY 4.0`, https://creativecommons.org/licenses/by/4.0/).
- **Transformation:** Filtered from 2,874 raw human pathways to the 1,564 pathways containing between 10 and 500 symbols in `inputs/universe.tsv`, formatted as `term_id\tdescription\tentity_ids...` in `inputs/pathways.gmt`.
- **Live Release 99 Currency Check (verified 2026-12-20):** Live Reactome Release 99 (archive SHA-256 `417d34232f689fbfcd9c6f292eaf4acc6d4b3c94da1151652fbb33a4024f4c36`; raw GMT SHA-256 `f017ebad3ddbf801b5abba06cb16b7339120415022332d0581c108ec90cac31b`; 2,888 raw human pathways -> `M = 1,573` eligible pathways) reproduces the identical 6 A→Z vs. Z→A BH flips (146 vs. 152 significant; canonical 153), the identical hidden 7th flip `R-HSA-163685` (0.0694 / 0.0669 -> 0.0396 canonical; exact 3.15M BH 146 Included, 7 Reversible, 1,420 Excluded), and the identical `8/32` non-local `R-HSA-114604` coupling with `PLCG2` pinned (BY 5%: 67 Included, 2 Reversible [`R-HSA-112314`, `R-HSA-4420097`], 1,504 Excluded). `inputs/pathways.gmt` stays frozen at Release 98 (`M = 1,564`) so every companion file reproduces identically.

## 4. Frozen Input File Digests (`inputs/`)

Zero raw GEO sequencing archives or restricted files are staged in this repository. All four derived public tables are openly licensed and verified by `verify_mapping_flips.py`:

- `inputs/universe.tsv`: 14,001 canonical HGNC symbols (header `entity_id`, 92,673 bytes) · SHA-256 `bf028a2b5349a03656fceded98cb51b20839a124634efb16c676a7a1245424ee`
- `inputs/query.tsv`: 13,919 mapped Ensembl genes (3,811 with `selected = 1`, 10,108 with `selected = 0`, 250,561 bytes) · SHA-256 `706adbacdfa15f637ddc839186157f9e575de9ffe83cb97d5e8b1c2cb311d9ea`
- `inputs/mapping.tsv`: 14,002 Ensembl-to-symbol candidate edges across the 13,919 mapped genes (316,721 bytes) · SHA-256 `21b3ff9302fbf0b260616165ff86adb1bff78813d409e89e5243cc313f19ccaa`
- `inputs/pathways.gmt`: 1,564 eligible Reactome Release 98 pathways (102,922 raw memberships, 716,489 bytes) · SHA-256 `7922d45ffdb92353e17c7c7f0913b5a940c2d91d960806b7ecb49033483bb572`

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
- **Lixiviant Workflows:**
  - `functional.audit-enrichment` v2: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.curation.v1` v1: https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` v1: https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Upstream Baseline Tools:** `org.Hs.eg.db` v3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `AnnotationDbi` v1.76.1 (https://bioconductor.org/packages/AnnotationDbi/), `DESeq2` v1.54.2 (https://bioconductor.org/packages/DESeq2/), `clusterProfiler` v4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `airway` v1.34.0 (https://bioconductor.org/packages/airway/), Reactome Human Pathways Release 98 & 99 (https://reactome.org/)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); Reactome Knowledgebase (DOI https://doi.org/10.1093/nar/gkad1025 & https://doi.org/10.1093/nar/gkaf1223, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); `org.Hs.eg.db` (`Artistic-2.0` https://opensource.org/license/artistic-2-0)
