# Data Provenance — NIST GIAB HG002 Callset Equivalence & Phasing Audit

All inputs in this case study are public, open-license human reference benchmarks for NIST Genome in a Bottle sample `HG002` (`NA24385`) on `GRCh38`. No restricted-access clinical cohorts or proprietary data were used.

## Upstream Public Files & SHA-256 Digests

| Input | Source & Accession | License | Size (bytes) | SHA-256 |
| :--- | :--- | :--- | ---: | :--- |
| `HG002_DV_BWA_SNV.vcf.gz` | Behera S. (2023), *Variant calls for HG001-07*, Zenodo `doi:10.5281/zenodo.10428664` (`DeepVariant 1.5.0`, BWA-MEM Illumina `GRCh38`, `PASS` filtered) | `CC BY 4.0` | 139,687,753 | `686595c5bf56baf8b0bec13bb58b4687a16b0c7a107113973506cd9d90bbee9c` |
| `HG002_GATK_BWA_SNV.vcf.gz` | Behera S. (2023), *Variant calls for HG001-07*, Zenodo `doi:10.5281/zenodo.10428664` (`GATK 4.2.5.0 HaplotypeCaller`, BWA-MEM Illumina `GRCh38`, unfiltered candidate calls `FILTER=.`) | `CC BY 4.0` | 277,234,550 | `8bb3efe1ca18710bf6e657bfd5e80cff2de73685744f0384c5679b509c80ea6e` |
| `HG002_GRCh38_CMRG_smallvar_v1.00.bed` | NIST GIAB `CMRG v1.00` (`ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/`) | `CC0` / Public Domain | 61,538 | `dc77803bb474802fd3213d2f3649076dc14675d3b3c0ae3284036be09d2813f7` |
| `GRCh38_CMRG_benchmark_gene_coordinates.bed` | NIST GIAB `CMRG v1.00` 273-gene coordinate table (`GRCh38/SupplementaryFiles/`) | `CC0` / Public Domain | 8,034 | `67ce028e3acc0f4946104b8a6e0b76ce1ba9da8eb8457e3d7185bd1e81cbf203` |
| `hg38_ncbiRefSeqSelect.txt.gz` | UCSC Genome Browser `hg38` RefSeq Select coding exons (`hgdownload.soe.ucsc.edu/goldenPath/hg38/database/`) | Public Domain | 2,521,395 | `c57ad06a75bf02c48a69ea233fa814e9f7d653b9b586d7f81435729cc1f49828` |

## Remote-Streamed Public Alignments & Ground-Truth Benchmarks

- **Short-read `HG002` Illumina 2×148 bp PCR-free WGS (~30× slice):** Streamed over the 88 multi-het coding `CMRG` intervals (971,582 bp across 71 genes) from NIST GIAB `HG002.GRCh38.60x.1.bam` (`CC0`) and downsampled reproducibly with `samtools view -s 42.5`.
- **Reference genome:** NIST GIAB `GRCh38` no-alt reference FASTA (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`, public domain).
- **Holdout truth benchmark:** NIST GIAB `T2T-HG002-Q100 v5.0q` phased small-variant benchmark (`GRCh38`, `CC0`) queried only after all `Variant` and `Sequence` runs completed.
- **Holdout physical single-molecule confirmation:** NIST GIAB `PacBio HiFi Revio 48×` `HG002` `GRCh38` alignments (`CC0`) queried via indexed `samtools view` over the `GALT`, `ZNF469`, `ECHS1`, `INPP5E`, `NACA`, and `SOHLH1` amplicon coordinates.

## Baseline Tool Versions

- `bcftools` 1.16 (`htslib` 1.16)
- `RTG Tools` 3.12.1 (`rtg vcfeval --ref-overlap --all-records`)
- `WhatsHap` 2.8 (`whatshap phase --ignore-read-groups`)
- `samtools` 1.16.1
- Python 3.13.5 (`matplotlib` 3.10.8 for dark-plate chart rendering; standard library only for `verify_hg002_witnesses.py`)
