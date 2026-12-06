# Data Provenance: Identifier Mapping Enrichment Flips

## 1. Expression Dataset

- **Study:** Blanca E. Himes et al. (2014), *"RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells"*, *PLOS ONE* 9(6): e99625.
- **Accession:** GEO `GSE52778` · Bioconductor `airway` package (4 human airway smooth muscle cell lines × 2 conditions: dexamethasone-treated vs. untreated).
- **License:** Creative Commons Attribution 4.0 (`CC BY 4.0`).
- **Differential Expression Contrast:** Paired `DESeq2` (`~ cell + dex`, pre-filtered to `rowSums(counts) >= 10`), yielding 16,139 tested Ensembl Gene IDs with zero `NA` adjusted p-values. Genes with `padj <= 0.05` are marked `selected = 1` in `inputs/query.tsv`.

## 2. Identifier Annotation Snapshot

- **Package:** Bioconductor 3.24 `org.Hs.eg.db` version `3.24.6` (`EGSOURCEDATE = 2026-Oct22`).
- **Source URL:** `https://bioconductor.org/packages/3.24/data/annotation/src/contrib/org.Hs.eg.db_3.24.6.tar.gz`
- **Tarball SHA-256:** `658d04f2927afe62d206317a5046518063c2be74b3764aa1ceb7b27c3240d77f`
- **License:** Artistic-2.0.
- **Transformation:** `ENSEMBL` to `SYMBOL` mapping extracted without collapsing 1-to-many rows (`inputs/mapping.tsv`). Of 16,139 tested Ensembl genes, 13,919 map to at least one HGNC symbol (2,220 unmapped non-coding or retired Ensembl IDs dropped prior to enrichment). The canonical fixed background (`inputs/universe.tsv`, `N = 14,001`) is the sorted union of candidate HGNC symbols across the 13,919 mapped Ensembl genes. Among the 3,811 selected DEGs (`padj <= 0.05`), 3,790 map uniquely and 21 (0.55%) map to multiple symbols (20 two-way rows and 1 three-way row, spanning 3,145,728 legal one-symbol-per-feature assignments).

## 3. Pathway Catalogue

- **Database:** Reactome Human Pathways, Release 98 (`ReactomePathways.gmt.zip`).
- **Source URL:** `https://reactome.org/download/current/ReactomePathways.gmt.zip`
- **Raw `ReactomePathways.gmt` SHA-256:** `a9feaa3ae9bbb746422cba77a669813de627fb15b7d7478b67c8d57020ec26ae`
- **License:** Creative Commons Attribution 4.0 (`CC BY 4.0`).
- **Transformation:** Filtered from 2,874 raw human pathways to the 1,564 pathways containing between 10 and 500 symbols in `inputs/universe.tsv`, formatted as `term_id\tdescription\tentity_ids...` in `inputs/pathways.gmt`.

## 4. Frozen Input File Digests (`inputs/`)

- `inputs/universe.tsv`: 14,001 canonical HGNC symbols (header `entity_id`) · SHA-256 `bf028a2b5349a03656fceded98cb51b20839a124634efb16c676a7a1245424ee`
- `inputs/query.tsv`: 13,919 mapped Ensembl genes (3,811 with `selected = 1`, 10,108 with `selected = 0`) · SHA-256 `706adbacdfa15f637ddc839186157f9e575de9ffe83cb97d5e8b1c2cb311d9ea`
- `inputs/mapping.tsv`: 14,002 Ensembl-to-symbol candidate edges across the 13,919 mapped genes · SHA-256 `21b3ff9302fbf0b260616165ff86adb1bff78813d409e89e5243cc313f19ccaa`
- `inputs/pathways.gmt`: 1,564 eligible Reactome Release 98 pathways (102,922 raw memberships) · SHA-256 `7922d45ffdb92353e17c7c7f0913b5a940c2d91d960806b7ecb49033483bb572`
