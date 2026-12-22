# Data Provenance and Checksums

Every public benchmark dataset, transcript annotation release, and upstream Biocontainer image used in this HG002 study is openly licensed and independently verifiable from the URLs and cryptographic digests recorded below (see `results/upstream_versions.json` and `sha256_manifest.json` for machine-readable records). No raw BAM alignments or bulk VCF archives are redistributed in this repository.

## Reference Assembly and Transcript Set

- **Assembly:** GRCh38.p14 primary assembly (`chr1` to `chr22`, `chrX`, `chrY`, `chrM`).
- **Transcript Annotation:** NCBI and EMBL-EBI MANE Release 1.5 (`GCF_000001405.40-RS_2025_08`, Ensembl Release 116; 19,437 total transcripts minus 74 MANE Plus Clinical = 19,363 MANE Select transcripts, minus 64 alt/fix contig, 70 non-coding/no-CDS, and 1 non-mod-3 *TMEM247* transcript = 19,228 valid primary mod-3 MANE Select coding transcripts).
  - Source URL: https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz
  - SHA-256: `69089bbc84d1d3c3ce31c2ed3f85b6c3169fb8836d092a082623c59a43fd22ef`
  - Primary paper: Morales J. et al., *Nature* 604, 310-315 (2022), https://doi.org/10.1038/s41586-022-04558-8

## Primary NIST GIAB HG002 Datasets (CC0 1.0 / Public Domain)

| Dataset | Source URL / DOI | Checksum | License |
| :--- | :--- | :--- | :--- |
| T2T-HG002-Q100 v5.0q small-variant benchmark | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz | MD5 `c71acc71069bf7cd7f51eb8fb0c1a1ab` | CC0 1.0 (https://creativecommons.org/publicdomain/zero/1.0/) |
| T2T-HG002-Q100 v5.0q benchmark BED | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed | MD5 `3366858af85875cbb3c579412ffa4c56` | CC0 1.0 |
| GIAB v4.2.1 small-variant benchmark (GRCh38) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz | MD5 `dc750b3807d4af1f7ffec852e9c2f771` | CC0 1.0 |
| GIAB CMRG v1.00 benchmark (273 genes) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/ (DOI https://doi.org/10.18434/mds2-2475) | NIST RM 8391 release | CC0 1.0 |
| HG002 60x Illumina PCR-free BAM (GRCh38) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam | Official GIAB archive | CC0 1.0 |
| HG002 48x PacBio HiFi Revio BAM (GRCh38-GIABv3) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam | MD5 `72721742ea4a90a8301e1086496d82c1` | CC0 1.0 |
| precisionFDA Truth Challenge V2 DeepVariant and GATK4 VCFs | https://precision.fda.gov/challenges/10 | Public NIST RM 8391 benchmark | Public open benchmark |

## Pinned Upstream Baseline Tools

| Tool | Version | Upstream Repository | Biocontainer Digest | License |
| :--- | :--- | :--- | :--- | :--- |
| Ensembl VEP | 116.3 (2026-10-09) | https://github.com/Ensembl/ensembl-vep | `sha256:3526b3392a14006be9a21195a12a41ba9deaee80eef2a2d8a8a9a97df20f5c24` | Apache-2.0 |
| SnpEff | 5.4c (2026-02-23) | https://github.com/pcingola/SnpEff | `sha256:832e86061ab3c1ef4339ec42f10fb98c4eaaecd498cd37d2bbe747e6bcc14de7` | MIT |
| bcftools | 1.25 (2026-10-27) | https://github.com/samtools/bcftools | `sha256:8c35865074cbcbeb59217e9cf1f7819ccc12301811bf0c086d57b364f3fa175b` | MIT/Expat |
| samtools | 1.25 (2026-10-27) | https://github.com/samtools/samtools | `sha256:d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1` | MIT/Expat |
| htslib | 1.25 (2026-10-27) | https://github.com/samtools/htslib | `sha256:23684fce065fca67fbfd8bba5c0cb8a8efa21cdb2035d6d13c1097bd94be55f7` | MIT/Expat |

## Sanitized Local Assets

All 19 primary literature and dataset DOIs are recorded with verified metadata in `results/citations_verified.json`. All companion scripts, sanitized tables, coordinate slices (`data/hero_exons_grch38.json`, `data/hero_loci_hg002.tsv`), and deterministic figures are checksummed in `sha256_manifest.json` and checked by `verify_haplotype_translation.py`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/vep-snpeff-phase-dependent-coding-consequences-mnv-compensatory-indels-paralog-hg002/
- **Lixiviant Platform & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Lixiviant Workflows:**
  - `variant.annotate`: https://lixiviant.ai/docs/modules/variant/annotate/
  - `sequence.phase-haplotypes.v1`: https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - `variant.infer_phase_function`: https://lixiviant.ai/docs/modules/variant/infer-phase-function/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** Ensembl VEP 116.3 (https://github.com/Ensembl/ensembl-vep), SnpEff 5.4c (https://github.com/pcingola/SnpEff), bcftools 1.25 (https://github.com/samtools/bcftools), samtools 1.25 (https://github.com/samtools/samtools), htslib 1.25 (https://github.com/samtools/htslib)
- **Primary Dataset & License:** NIST GIAB HG002 T2T-Q100 v5.0q, GIAB v4.2.1, CMRG v1.00, precisionFDA V2, and MANE v1.5 (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, DOI https://doi.org/10.18434/mds2-2475, CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/)
