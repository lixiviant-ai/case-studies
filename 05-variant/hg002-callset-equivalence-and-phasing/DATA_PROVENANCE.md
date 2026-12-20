# Data Provenance — NIST GIAB HG002 Callset Equivalence & Phasing Audit

All inputs in this case study are public, open-license human reference benchmarks for NIST Genome in a Bottle sample `HG002` (`NA24385`) on `GRCh38`. No restricted-access clinical cohorts or proprietary data were used.

## Upstream Public Files & SHA-256 Digests

| Input | Source & Accession | License | Size (bytes) | SHA-256 |
| :--- | :--- | :--- | ---: | :--- |
| `HG002_DV_BWA_SNV.vcf.gz` | Behera S. (2023), *Variant calls for HG001-07*, Zenodo [`doi:10.5281/zenodo.10428664`](https://doi.org/10.5281/zenodo.10428664) (`DeepVariant 1.5.0`, BWA-MEM Illumina `GRCh38`, `PASS` filtered) | [`CC BY 4.0`](https://creativecommons.org/licenses/by/4.0/) | 139,687,753 | `686595c5bf56baf8b0bec13bb58b4687a16b0c7a107113973506cd9d90bbee9c` |
| `HG002_GATK_BWA_SNV.vcf.gz` | Behera S. (2023), *Variant calls for HG001-07*, Zenodo [`doi:10.5281/zenodo.10428664`](https://doi.org/10.5281/zenodo.10428664) (`GATK 4.2.5.0 HaplotypeCaller`, BWA-MEM Illumina `GRCh38`, unfiltered candidate calls `FILTER=.`) | [`CC BY 4.0`](https://creativecommons.org/licenses/by/4.0/) | 277,234,550 | `8bb3efe1ca18710bf6e657bfd5e80cff2de73685744f0384c5679b509c80ea6e` |
| `HG002_GRCh38_CMRG_smallvar_v1.00.bed` | NIST GIAB [`CMRG v1.00`](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.bed) | [`CC0 1.0`](https://creativecommons.org/publicdomain/zero/1.0/) / Public Domain | 61,538 | `dc77803bb474802fd3213d2f3649076dc14675d3b3c0ae3284036be09d2813f7` |
| `GRCh38_CMRG_benchmark_gene_coordinates.bed` | NIST GIAB [`CMRG v1.00` 273-gene coordinate table](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SupplementaryFiles/GRCh38_CMRG_benchmark_gene_coordinates.bed) | [`CC0 1.0`](https://creativecommons.org/publicdomain/zero/1.0/) / Public Domain | 8,034 | `67ce028e3acc0f4946104b8a6e0b76ce1ba9da8eb8457e3d7185bd1e81cbf203` |
| `hg38_ncbiRefSeqSelect.txt.gz` | UCSC Genome Browser [`hg38` RefSeq Select coding exons](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz) | Public Domain | 2,521,395 | `c57ad06a75bf02c48a69ea233fa814e9f7d653b9b586d7f81435729cc1f49828` |
| `HG002.GRCh38.60x.1.bam.bai` | NIST GIAB [`HG002` Illumina 60× BAM index](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam.bai) | [`CC0 1.0`](https://creativecommons.org/publicdomain/zero/1.0/) / Public Domain | 9,265,912 | `33e3f74ec299c035a7d9a6cce9f12591816056e2fb28682f9e3f2406866185b4` |
| `HG002_GRCh38_v5.0q_cmrg.vcf.gz` | NIST GIAB [`T2T-HG002-Q100 v5.0q`](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz) (`CMRG` slice) | [`CC0 1.0`](https://creativecommons.org/publicdomain/zero/1.0/) / Public Domain | 131,086 | `c1d078bde67dadc55d7e850be35a3f805b97c6d5437bc312dafd9bf894fda786` |
| `HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz` | NIST GIAB [`CMRG v1.00` small-variant benchmark VCF](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz) | [`CC0 1.0`](https://creativecommons.org/publicdomain/zero/1.0/) / Public Domain | 231,237 | `80f18efa283d953cfc615d30dd01b1ff80debcc46f52042b942da783acd48da2` |

## Remote-Streamed Public Alignments & Blinded Ground-Truth Benchmarks

- **Short-read `HG002` Illumina 2×148 bp PCR-free WGS (~30× slice):** Streamed over the multi-het coding `CMRG` intervals from NIST GIAB `HG002.GRCh38.60x.1.bam` (`CC0`) and downsampled reproducibly with `samtools view -s 42.5`.
- **Reference genome:** NIST GIAB `GRCh38` no-alt reference FASTA (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`, public domain) and `GRCh38.p14` sequence slices for primer and sample-material screening.
- **Blinded truth benchmark:** NIST GIAB `T2T-HG002-Q100 v5.0q` phased small-variant benchmark (`GRCh38`, `CC0`) queried only after all `Variant` and `Sequence` runs completed.
- **Blinded physical single-molecule confirmation:** NIST GIAB `PacBio HiFi Revio 48×` `HG002` `GRCh38` alignments (`CC0`) queried via indexed `samtools view` over the `GALT`, `ZNF469`, `ECHS1`, `INPP5E`, `NACA`, and `SOHLH1` amplicon coordinates.

## Baseline Tool Versions & Upstream Currency

- [`bcftools`](https://github.com/samtools/bcftools/releases/tag/1.25): `1.16` run (`1.25` latest release)
- [`samtools`](https://github.com/samtools/samtools/releases/tag/1.25): `1.16.1` run (`1.25` latest release)
- [`RTG Tools`](https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.13): `3.12.1` run (`rtg vcfeval --ref-overlap --all-records`; `3.13` latest release)
- [`hap.py`](https://github.com/Illumina/hap.py/releases/tag/v0.3.15): `v0.3.15` (cited benchmark comparator)
- [`WhatsHap`](https://pypi.org/project/whatshap/): `2.8` (`whatshap phase --ignore-read-groups`; latest release)
- [`LongPhase`](https://github.com/twolinin/longphase/releases/tag/v2.1.2): `v2.1.2` (cited chromosome-scale comparator)
- [`DeepVariant`](https://github.com/google/deepvariant/releases/tag/v1.10.0) & [`GATK`](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0): `1.5.0` & `4.2.5.0` archived in Zenodo `10428664` (`v1.10.0` & `4.7.0.0` latest releases)
- Python `3.13.5` (`matplotlib` `3.10.8` for dark-plate chart rendering; standard library only for `verify_hg002_equivalence.py`)

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/
- **Lixiviant Workflows:**
  - `variant.compare_callsets`: https://lixiviant.ai/docs/modules/variant/compare-callsets/
  - `variant.infer_phase_function`: https://lixiviant.ai/docs/modules/variant/infer-phase-function/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
  - `sequence.phase-haplotypes.v1`: https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - `sequence.design-phasing-panel.v1`: https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/
- **Upstream Baseline Tools:** `bcftools` 1.16 run / 1.25 latest (https://github.com/samtools/bcftools/releases/tag/1.25), `RTG Tools` (`rtg vcfeval`) 3.12.1 run / 3.13 latest (https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.13), `hap.py` v0.3.15 (https://github.com/Illumina/hap.py/releases/tag/v0.3.15), `WhatsHap` 2.8 (https://pypi.org/project/whatshap/), `LongPhase` v2.1.2 (https://github.com/twolinin/longphase/releases/tag/v2.1.2), `DeepVariant` 1.5.0 archive / v1.10.0 latest (https://github.com/google/deepvariant/releases/tag/v1.10.0), `GATK` 4.2.5.0 archive / 4.7.0.0 latest (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)
- **Primary Dataset & License:** Behera S. (2023), Zenodo `10.5281/zenodo.10428664` (https://doi.org/10.5281/zenodo.10428664, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); NIST GIAB `HG002` `GRCh38` `CMRG v1.00` (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/, DOI https://doi.org/10.1038/s41587-021-01158-1) & `T2T-HG002-Q100 v5.0q` (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, `CC0 1.0` https://creativecommons.org/publicdomain/zero/1.0/)
