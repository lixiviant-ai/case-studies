#!/usr/bin/env bash
# Reproducible baseline runner for Ensembl VEP 116.3, SnpEff 5.4c, and bcftools csq 1.25
# on NIST GIAB HG002 (GRCh38) using identical NCBI/EMBL-EBI MANE Select v1.5 transcripts.
# Requires: docker, curl, python3 (zero proprietary dependencies).
set -euo pipefail

WORKDIR="${1:-./hg002_mane_audit}"
mkdir -p "${WORKDIR}/refs" "${WORKDIR}/work" "${WORKDIR}/baselines"

echo "=== 1. Download official MANE v1.5 & NIST GIAB HG002 truth sets ==="
curl -fsSL -o "${WORKDIR}/refs/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz" \
  "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz"
curl -fsSL -o "${WORKDIR}/refs/MANE.GRCh38.v1.5.summary.txt.gz" \
  "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz"
curl -fsSL -o "${WORKDIR}/refs/HG002_GRCh38_v5.0q_smvar.vcf.gz" \
  "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz"
curl -fsSL -o "${WORKDIR}/refs/HG002_GRCh38_v5.0q_smvar.benchmark.bed" \
  "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed"
curl -fsSL -o "${WORKDIR}/refs/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
  "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"

echo "=== 2. Verify NIST v5.0q MD5 checksum ==="
echo "c71acc71069bf7cd7f51eb8fb0c1a1ab  ${WORKDIR}/refs/HG002_GRCh38_v5.0q_smvar.vcf.gz" | md5sum -c -
echo "3366858af85875cbb3c579412ffa4c56  ${WORKDIR}/refs/HG002_GRCh38_v5.0q_smvar.benchmark.bed" | md5sum -c -

echo "=== 3. Pinned Biocontainer commands (assuming GRCh38 primary FASTA & coding-sliced VCFs in ${WORKDIR}/work) ==="
VEP_IMG="quay.io/biocontainers/ensembl-vep:116.3--pl5321h663502d_0"
SNPEFF_IMG="quay.io/biocontainers/snpeff:5.4.0c--hdfd78af_0"
BCF_IMG="quay.io/biocontainers/bcftools:1.25--h118bc1c_1"
SAM_IMG="quay.io/biocontainers/samtools:1.25--h9dcdb79_0"
HTS_IMG="quay.io/biocontainers/htslib:1.25--ha79157c_0"

echo "Index shared MANE Select v1.5 GFF3 (19,228 valid primary mod-3 coding transcripts):"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${HTS_IMG} sh -c 'bgzip -c /work/mane_select_v15_19228.gff3 > /work/mane_select_v15_19228.gff3.gz && tabix -p gff /work/mane_select_v15_19228.gff3.gz'"
echo "Ensembl VEP 116.3 (--gff mode, 0 GB cache):"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${VEP_IMG} vep -i /work/hg002_v50q_mane_coding.vcf -o /work/baselines/vep_v50q.vcf --vcf --force_overwrite --gff /work/mane_select_v15_19228.gff3.gz --fasta /work/grch38_primary_chr.fa --hgvs --symbol --no_stats --fork 4"
echo "SnpEff 5.4c (custom MANE Select v1.5 database built from identical GFF3 + GRCh38 FASTA):"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${SNPEFF_IMG} snpEff -Xmx4g ann -c /work/snpeff_db/snpEff.config -noStats GRCh38_MANE15 /work/hg002_v50q_mane_coding.vcf > /work/baselines/snpeff_v50q.vcf"
echo "bcftools csq 1.25 (phased -p r, local -l, unphased -p a [assume cis], -p s [skip unphased hets]):"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${BCF_IMG} bcftools csq -f /work/grch38_primary_chr.fa -g /work/mane_select_v15_19228_bcftools.gff3.gz -p r /work/hg002_v50q_mane_coding.vcf -Oz -o /work/baselines/bcsq_v50q_phased_r.vcf.gz"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${BCF_IMG} bcftools csq -f /work/grch38_primary_chr.fa -g /work/mane_select_v15_19228_bcftools.gff3.gz -p a /work/hg002_dv_mane_coding.vcf -Oz -o /work/baselines/bcsq_dv_pa.vcf.gz"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${BCF_IMG} bcftools csq -f /work/grch38_primary_chr.fa -g /work/mane_select_v15_19228_bcftools.gff3.gz -p s /work/hg002_dv_mane_coding.vcf -Oz -o /work/baselines/bcsq_dv_ps.vcf.gz"
echo "samtools 1.25 HTTP-range BAM slicing (HG002 60x Illumina & 48x PacBio Revio HiFi):"
echo "  docker run --rm -v ${WORKDIR}/work:/work ${SAM_IMG} samtools view -b -o /work/DNAH11_illumina.bam https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam chr7:21542300-21544400"
