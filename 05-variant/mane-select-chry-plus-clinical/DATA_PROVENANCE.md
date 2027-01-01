# Data Provenance and Licensing

This companion folder supports the canonical analysis [Does MANE Select include chrY? Why 28 transcript choices changed](https://lixiviant.ai/analyses/mane-select-chry-plus-clinical/). Every shipped table and figure traces directly to six checksum-pinned public release files from the joint NCBI and EMBL-EBI MANE Human Release 1.5 on GRCh38.p14. No raw compressed NCBI archives, individual genomes, variant callsets, HG002 genotypes, clinical records, or hosted API payloads are redistributed or uploaded here.

## 1. Primary Public Release and Checksum Pins

- **Primary Publication:** [Morales et al. (2022)](https://doi.org/10.1038/s41586-022-04558-8), *Nature* 604(7905):310-315.
- **Public Release Directory:** [NCBI and EMBL-EBI MANE Human Release 1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) (`README_versions.txt` identifies MANE Version 1.5, NCBI RefSeq Annotation Release `GCF_000001405.40-RS_2025_08`, and Ensembl Release 116; live publisher digests verified separately against `md5checksums.txt`; project overview at [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/)).
- **Attribution and Reuse Terms:** Joint NCBI and EMBL-EBI open reference release; credit both NCBI and EMBL-EBI and consult [NCBI data-use policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) for reuse terms. Repository scripts and documentation follow the companion repository license; upstream maintainers have not endorsed this analysis.
- **Six Pinned Inputs (`sources.json`, 43,517,320 bytes compressed total):** `replay.py` enforces exact byte counts, SHA-256 digests, and publisher MD5 digests from `sources.json` before parsing:

| Archive (`release_1.5/`) | Bytes | SHA-256 | NCBI MD5 |
| :--- | ---: | :--- | :--- |
| `MANE.GRCh38.v1.5.summary.txt.gz` | 1,115,288 | `d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c` | `5e82e39c3a0954405cee2163fb7ca2ee` |
| `MANE.GRCh38.v1.5.ensembl_genomic.gff.gz` | 10,349,746 | `69089bbc84d1d3c3ce31c2ed3f85b6c3169fb8836d092a082623c59a43fd22ef` | `c1098e415dd549f27e13b2c0833d3057` |
| `MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz` | 8,634,035 | `71d4b3c89c9d948683bf0db5d81b00d9ae9f3b943177b74cbd87e68f08e34d66` | `e1987a7ad9b004a04c28c3500da116f2` |
| `MANE.GRCh38.v1.5.refseq_genomic.gff.gz` | 8,271,212 | `040f0d4056de2e9a416cd52bc20ff07ef403baadf5f5968faf188907893f6002` | `011190055c489f332fb8995fe00822c7` |
| `MANE.GRCh38.v1.5.ensembl_protein.faa.gz` | 7,966,056 | `49b71a5acb492cf692f990b584134528877f47b39d4539e1b9f05f607498b71a` | `e8c876f5342c95f99b70eff72096b7fc` |
| `MANE.GRCh38.v1.5.refseq_protein.faa.gz` | 7,180,983 | `b12307f98481b6d8c4e17d9ecd1856ee1f64a63db6507ff7529f669e26f6f372` | `efadce6e19c3c7acfd356cf7915c31bd` |

## 2. Software Verification and Scope Boundaries

- **Standard-Library Core Replay and Offline Verifier:** `replay.py` and `check.py` run on standard-library Python (verified on Python 3.13.5 without third-party packages), cross-checking all 19,437 summary rows and 19,367 coding entries (100% RefSeq/Ensembl protein identity). They also verify all 19,366 GFF3-versus-GTF +3-bp stop-codon differences (71 with 0-bp difference: 70 absent CDS plus TMEM247), all 135 disjoint HG002 Select exclusions (including SHANK3 on patch `NW_015148969.2` and TMEM247 at 659 bp; matching the prior HG002 study's `MANE.GRCh38.v1.5.ensembl_genomic.gff.gz` SHA-256 `69089bbc...`), and all 128 summary-matched transcript lists.
- **Standard-Library Longest-CDS Extension:** `check_mane_choices.py` reads four pinned archives in `cache/` (`summary`, Ensembl GTF, and both protein FASTAs), verifies their SHA-256 digests, checks chrY, SHANK3, GNAS, SCN8A, and SCN2A residue labels, and reproduces `tables/rule_changes.csv` (44 rows; 33 direct first-versus-longest disagreements) and `tables/tie_cases.csv` (8 rows) byte-for-byte.
- **Optional pandas Verification:** `pandas_check.py` verified `drop_duplicates(keep="first"|"last")` in both original order (28 and 46) and reversed order (46 and 28) using pandas 2.3.3 ([McKinney, 2010](https://doi.org/10.25080/majora-92bf1922-00a); matching [pandas 3.1.2 `drop_duplicates` documentation](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.drop_duplicates.html)).
- **Annotation Standards and VEP Documentation:** Separate GTF `CDS` and `stop_codon` features follow the [GENCODE GTF format description](https://www.gencodegenes.org/pages/data_format.html), while GTF-union / GFF3 equivalence was verified directly across the MANE v1.5 files compared here. Pre-rerun checklist options reference [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html) ([McLaren et al., 2016](https://doi.org/10.1186/s13059-016-0974-4)); zero VEP, SnpEff, or bcftools executions were run for this study.
- **Hosted Workflow Boundary:** Zero VCFs or hosted Lixiviant jobs were executed for this audit. Public documentation for [`variant.annotate`](https://lixiviant.ai/docs/modules/variant/annotate/) (version 1, 5 credits per run; accepts request JSON, source VCF, matching reference including `human-grch38-p14-primary-v1`, and explicit transcript models via `request.transcripts`, linking output alleles to original VCF records and ALT values in `record_lineage.jsonl.gz` and flagging unresolved coding consequences; strictly research-only per [Lixiviant Terms](https://lixiviant.ai/terms/)) is linked solely for readers moving to separate downstream allele annotation.

## 3. Shipped Tables

| File | Rows | Scope and description |
| :--- | ---: | :--- |
| `tables/policies.csv` | 4 | Filtered coding totals across chrY and Plus Clinical combinations (19,228, 19,185, 19,302, 19,259) with distinct GeneIDs |
| `tables/exclusions.csv` | 135 | Disjoint Select exclusions reaching 19,228 (`off_list` 64 including SHANK3, `no_CDS` 70, `nontriplet` 1 TMEM247) |
| `tables/membership.csv` | 117 | Directional accession changes from 19,228 to 19,259 (43 chrY Select removed, 74 Plus added) |
| `tables/substitutions.csv` | 74 | Complete first-row (28) and last-row (46) swaps across 73 GeneIDs (GNAS appears in both) |
| `tables/pairs.csv` | 74 | Select-vs-Plus comparisons with spans, GTF/GFF3 exclusive CDS counts, intervals, and protein lengths |
| `tables/seven.csv` | 7 | The 7 length-matched genes (CACNA1C, DNM1, GRIA3, NEB, SCN2A, SCN8A, SLC39A14) |
| `tables/blocks.csv` | 1,308 | 1-based inclusive 5'-to-3' exon (660) and CDS (648) coordinates for all 14 transcripts in `seven.csv` |
| `tables/rule_changes.csv` | 44 | All genes changed by first-row or longest-CDS rules (33 direct disagreements; generated by `check_mane_choices.py`) |
| `tables/tie_cases.csv` | 8 | All 8 longest-CDS tied genes (`seven.csv` plus GATA2) with file-order tie outcomes (generated by `check_mane_choices.py`) |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/mane-select-chry-plus-clinical/
- **Companion Analyses:**
  - Phase-dependent coding consequences in HG002: https://lixiviant.ai/analyses/vep-snpeff-phase-dependent-coding-consequences-mnv-compensatory-indels-paralog-hg002/
  - Same-hits enrichment background: https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflows:**
  - `variant.annotate`: https://lixiviant.ai/docs/modules/variant/annotate/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Primary Dataset & Method References:** [Morales et al. (2022)](https://doi.org/10.1038/s41586-022-04558-8), [NCBI and EMBL-EBI MANE v1.5 Release](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/), [NCBI MANE Overview](https://www.ncbi.nlm.nih.gov/refseq/MANE/), [NCBI Data-Use Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/), [NCBI Insights MANE v1.5 Release Post](https://ncbiinsights.ncbi.nlm.nih.gov/2026/03/10/mane-v1-5/), [McKinney (2010)](https://doi.org/10.25080/majora-92bf1922-00a), [pandas `drop_duplicates` Docs](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.drop_duplicates.html), [McLaren et al. (2016)](https://doi.org/10.1186/s13059-016-0974-4), [Ensembl VEP Options](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html), [GENCODE GTF Format Description](https://www.gencodegenes.org/pages/data_format.html)
