#!/usr/bin/env bash
# Reproducible baseline phasing script for NIST GIAB HG002 (GRCh38) across 104 multi-het clinical genes
# (ACMG SF v3.2 + CPIC Level A + GIAB CMRG v1.00) using HTTP range slices only.
#
# Tested versions:
#   - WhatsHap 2.8 (MIT)
#   - HapCUT2 v1.3.4 (BSD-2-Clause)
#   - LongPhase v2.1.2 (GPL-3.0)
#   - samtools 1.21 / bcftools 1.21 (htslib 1.21)
#
# Required local inputs:
#   REF_FASTA      : GRCh38 no-alt reference FASTA (+ .fai)
#   PANEL_BED      : 104-gene merged BED intervals (2.87 Mb)
#   UNPHASED_VCF   : Strictly unphased (0/1 GT-only) HG002 heterozygous SNV+indel VCF
set -euo pipefail

REF_FASTA="${REF_FASTA:-GRCh38-no-alt.fa}"
PANEL_BED="${PANEL_BED:-clinical_104_genes.bed}"
UNPHASED_VCF="${UNPHASED_VCF:-hg002_clinical104_unphased_hets.vcf}"
OUT_DIR="${OUT_DIR:-./phasing_outputs}"
mkdir -p "$OUT_DIR/bams" "$OUT_DIR/phased" "$OUT_DIR/truth"

ILLUMINA_60X_URL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam"
HIFI_REVIO_48X_URL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam"
T2T_V5Q_TRUTH_URL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz"

# 1. Compress and index strictly unphased heterozygous VCF
bgzip -f -c "$UNPHASED_VCF" > "${UNPHASED_VCF}.gz"
tabix -f -p vcf "${UNPHASED_VCF}.gz"

# 2. Fetch orthogonal T2T-HG002-Q100 v5.0q assembly truth sliced to the 104-gene BED
bcftools view -R "$PANEL_BED" -Oz -o "$OUT_DIR/truth/hg002_t2t_v5.0q_truth.vcf.gz" "$T2T_V5Q_TRUTH_URL"
tabix -f -p vcf "$OUT_DIR/truth/hg002_t2t_v5.0q_truth.vcf.gz"

# 3. HTTP range slice Arm A (~30x Illumina PCR-free, seed 42.5 -> realized 29.39x)
samtools view -@ 4 -b -h -M -L "$PANEL_BED" -s 42.5 "$ILLUMINA_60X_URL" \
  | samtools sort -@ 4 -o "$OUT_DIR/bams/illumina30x.bam" -
samtools index "$OUT_DIR/bams/illumina30x.bam"

# 4. HTTP range slice Arm B (PacBio HiFi Revio 48x -> deterministic 10x & 15x screening depths)
samtools view -@ 4 -b -h -M -L "$PANEL_BED" "$HIFI_REVIO_48X_URL" \
  | samtools sort -@ 4 -o "$OUT_DIR/bams/hifi48x.bam" -
samtools index "$OUT_DIR/bams/hifi48x.bam"
samtools view -@ 4 -b -h -s 42.2083 "$OUT_DIR/bams/hifi48x.bam" -o "$OUT_DIR/bams/hifi10x.bam"
samtools index "$OUT_DIR/bams/hifi10x.bam"
samtools view -@ 4 -b -h -s 42.3125 "$OUT_DIR/bams/hifi48x.bam" -o "$OUT_DIR/bams/hifi15x.bam"
samtools index "$OUT_DIR/bams/hifi15x.bam"

# 5. Run WhatsHap 2.8 (default 15 vs. sensitivity 20), HapCUT2 v1.3.4, and LongPhase v2.1.2 (def & -q 20)
for arm in illumina30x hifi10x hifi15x; do
  bam="$OUT_DIR/bams/${arm}.bam"
  whatshap phase --reference "$REF_FASTA" --ignore-read-groups --internal-downsampling 15 \
    -o "$OUT_DIR/phased/${arm}_whatshap_mc15.vcf.gz" "${UNPHASED_VCF}.gz" "$bam"
  tabix -f -p vcf "$OUT_DIR/phased/${arm}_whatshap_mc15.vcf.gz"

  whatshap phase --reference "$REF_FASTA" --ignore-read-groups --internal-downsampling 20 \
    -o "$OUT_DIR/phased/${arm}_whatshap_mc20.vcf.gz" "${UNPHASED_VCF}.gz" "$bam"
  tabix -f -p vcf "$OUT_DIR/phased/${arm}_whatshap_mc20.vcf.gz"

  if [ "$arm" = "illumina30x" ]; then
    extractHAIRS --indels 1 --mmq 20 --mbq 13 --bam "$bam" --VCF "$UNPHASED_VCF" \
      --ref "$REF_FASTA" --out "$OUT_DIR/phased/${arm}_hapcut2.hairs"
  else
    extractHAIRS --pacbio 1 --indels 1 --mmq 20 --mbq 13 --bam "$bam" --VCF "$UNPHASED_VCF" \
      --ref "$REF_FASTA" --out "$OUT_DIR/phased/${arm}_hapcut2.hairs"
    longphase phase -s "$UNPHASED_VCF" -b "$bam" -r "$REF_FASTA" -t 4 --pb --indels \
      -o "$OUT_DIR/phased/${arm}_longphase_def"
    longphase phase -s "$UNPHASED_VCF" -b "$bam" -r "$REF_FASTA" -t 4 --pb --indels -q 20 \
      -o "$OUT_DIR/phased/${arm}_longphase_q20"
  fi
  HAPCUT2 --fragments "$OUT_DIR/phased/${arm}_hapcut2.hairs" --VCF "$UNPHASED_VCF" \
    --output "$OUT_DIR/phased/${arm}_hapcut2.blocks" --outvcf 1
done
