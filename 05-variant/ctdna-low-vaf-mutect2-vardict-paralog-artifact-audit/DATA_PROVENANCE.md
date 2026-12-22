# Data Provenance: ctDNA Low-VAF Depth Scaling & Paralog Artifact Audit

All inputs in this study are open-access public sequencing datasets and reference benchmarks. No restricted-access clinical cohorts, private patient data, or raw BAM/SRA/VCF bytes are redistributed in this companion folder; `01_fetch_public_slices.sh` fetches every upstream asset directly from NCBI SRA Open Data S3, Figshare, and NIST GIAB FTP.

## SEQC2 Liquid Biopsy Proficiency Study (SRP296025)

- **Primary SRA Study:** SRP296025 (https://www.ncbi.nlm.nih.gov/sra/?term=SRP296025, Open SRA; Deveson et al., *Nature Biotechnology* 2021, https://doi.org/10.1038/s41587-021-00857-z; Gong et al., *Scientific Data* 2022, https://doi.org/10.1038/s41597-022-01276-8).
- **Truth Sets & Target BEDs:** Figshare 10.6084/m9.figshare.19092086 (https://doi.org/10.6084/m9.figshare.19092086, `Panel_BED_files.zip`, CC BY 4.0) and 10.6084/m9.figshare.13511829 (https://doi.org/10.6084/m9.figshare.13511829, `CTR_hg38.bed.gz`, `KnownNegatives_hg38.bed.gz`, `KnownPositives_hg19ToHg38.vcf.gz`, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/).
- **Evaluated Runs (14 Roche AVENIO ROC2 cfDNA runs; exact SRA and aligned BAM SHA-256 digests recorded in `results/arm_a_run_manifest.csv`):**
  - 4 ST10 0%-tumor negative controls (Sample Bf, 25 ng): `SRR13209661`, `SRR13209660`, `SRR13209649`, `SRR13209638`
  - 4 ST10 low-VAF test libraries (Sample Ef, 25 ng): `SRR13209657`, `SRR13209656`, `SRR13209655`, `SRR13209654`
  - 4 independent-laboratory ST20 Panel of Normals libraries (Sample Bf, 25 ng): `SRR13209644`, `SRR13209643`, `SRR13209642`, `SRR13209641`
  - 2 ST10 same-library internal-standard controls (Sample EfIS, 50 ng): `SRR13209653`, `SRR13209652`
- **Target Universe (GRCh38):** `LBx_ROC_hg38.bed` (226,176 bp); ROC ∩ CTR_hg38 (103,569 bp); ROC ∩ KnownNegatives (47,127 bp); 128 pure Sample A diluted somatic targets (32 at >=0.5% VAF, 49 in 0.2% to <0.5% VAF, and 47 below 0.2% VAF; 49 of 177 KnownPositives in ROC ∩ CTR_hg38 are germline Sample B alleles and were excluded).

## Consented NIST GIAB HG002 (NA24385, GRCh38)

- **Reference Sample & Benchmarks:** Consented public NIST GIAB HG002 (NA24385; Zook et al., *Scientific Data* 2016, https://doi.org/10.1038/sdata.2016.25), CMRG v1.00 (https://doi.org/10.18434/mds2-2475; Wagner et al., *Nature Biotechnology* 2022, https://doi.org/10.1038/s41587-021-01158-1), and T2T-HG002-Q100 v5.0q (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, Open Consented Public).
- **Alignments Streamed by HTTP-Range Slices (`01_fetch_public_slices.sh`):**
  - Illumina 60× 2×148 bp NIST Novoalign BAM (`HG002.GRCh38.60x.1.bam`) plus full-GRCh38 realignment of the identical paired reads with `bwa 0.7.19 mem`.
  - PacBio HiFi Revio 48× GRCh38 alignment (`HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam`).
- **Gene Slices (GRCh38):** *CHEK2* (55,078 bp window; 54,679 bp benchmarked in v5.0q), *PMS2* (39,125 bp; 0 bp benchmarked in v5.0q), *PMS2CL* decoy window, and unique-sequence controls *TP53* (20,070 bp) and *KRAS* (46,684 bp), plus a 2.375 Mb GRCh38 paralog decoy atlas for amplicon screening.

## Pinned Baseline Software (`results/upstream_versions.json`)

- GATK4 4.7.0.0 (`Mutect2`, `LearnReadOrientationModel`, `FilterMutectCalls`, `GenomicsDBImport`, `CreateSomaticPanelOfNormals`; BSD-3-Clause; https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)
- VarDictJava 1.8.4 (MIT; https://github.com/AstraZeneca-NGS/VarDictJava)
- LoFreq 2.1.5 (upstream 2020-07-17; Bioconda build 2026-07-15; MIT; https://github.com/CSB5/lofreq)
- BWA 0.7.19-r1273 (GPL-3.0; https://github.com/lh3/bwa/releases/tag/v0.7.19) and BWA-MEM2 2.3 (MIT; https://github.com/bwa-mem2/bwa-mem2/releases/tag/v2.3)
- SAMtools 1.25 and BCFtools 1.25 (MIT; https://github.com/samtools/samtools/releases/tag/1.25 and https://github.com/samtools/bcftools/releases/tag/1.25)
- minimap2 2.31-r1302 (MIT; https://github.com/lh3/minimap2), NCBI SRA Toolkit 3.4.1 (Public Domain; https://github.com/ncbi/sra-tools), OpenJDK 17.0.21.1, and R 4.5.3.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit/
- **Lixiviant Workflows:**
  - `variant.audit_low_vaf_and_quality`: https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** GATK4 Mutect2 4.7.0.0 (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0), VarDictJava 1.8.4 (https://github.com/AstraZeneca-NGS/VarDictJava), LoFreq 2.1.5 (https://github.com/CSB5/lofreq), BWA 0.7.19 (https://github.com/lh3/bwa/releases/tag/v0.7.19), SAMtools 1.25 (https://github.com/samtools/samtools/releases/tag/1.25), BCFtools 1.25 (https://github.com/samtools/bcftools/releases/tag/1.25)
- **Primary Dataset & License:** Deveson et al. (2021) & Gong et al. (2022), FDA SEQC2 SRP296025 (https://www.ncbi.nlm.nih.gov/sra/?term=SRP296025, Figshare https://doi.org/10.6084/m9.figshare.19092086 & https://doi.org/10.6084/m9.figshare.13511829, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); NIST GIAB HG002 GRCh38 CMRG v1.00 (https://doi.org/10.18434/mds2-2475) & T2T-HG002-Q100 v5.0q (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, Open Consented Public)
