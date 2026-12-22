#!/usr/bin/env bash
# Reproducible baseline somatic calling pipeline (GATK 4.7.0.0 Mutect2 + F1R2 + PoN,
# VarDictJava 1.8.4, LoFreq 2.1.5) for Arm A (SEQC2 ROC2 depth-scaling) and Arm B (GIAB HG002).
# Requires pinned tools listed in environment.yml and results/upstream_versions.json.
set -euo pipefail

REF_FASTA="${1:?Usage: $0 <GRCh38.p14.fa> <workdir>}"
WORKDIR="${2:-./work}"
BED_ROC="${WORKDIR}/refs/roc_ctr_pms2_nc.bed"
BED_ARM_B="${WORKDIR}/refs/arm_b_regions.bed"

mkdir -p "$WORKDIR/baselines/arm_a/pon_st20" "$WORKDIR/baselines/arm_b" "$WORKDIR/baselines/arm_b_bwamem"

echo "=== Verifying Pinned Baseline Tool Versions ==="
gatk --version | head -n 3
bwa 2>&1 | grep -i "^Version:" || true
samtools --version | head -n 1
bcftools --version | head -n 1
lofreq version | head -n 1

echo "=== 1. Arm A: Build Independent-Lab ST20 Sample Bf Panel of Normals (GATK 4.7.0.0) ==="
PON_DIR="$WORKDIR/baselines/arm_a/pon_st20"
PON_ARGS=""
for SRR in SRR13209644 SRR13209643 SRR13209642 SRR13209641; do
  BAM="$WORKDIR/bams/${SRR}.bam"
  VCF="$PON_DIR/${SRR}_pon_in.vcf.gz"
  gatk Mutect2 \
    -R "$REF_FASTA" \
    -I "$BAM" \
    -L "$BED_ROC" \
    --native-pair-hmm-threads 4 \
    --max-mnp-distance 0 \
    -O "$VCF"
  PON_ARGS="$PON_ARGS -V $VCF"
done

rm -rf "$PON_DIR/pon_gdb"
gatk GenomicsDBImport \
  -R "$REF_FASTA" \
  -L "$BED_ROC" \
  --merge-input-intervals true \
  --genomicsdb-workspace-path "$PON_DIR/pon_gdb" \
  $PON_ARGS
gatk CreateSomaticPanelOfNormals \
  -R "$REF_FASTA" \
  -V "gendb://${PON_DIR}/pon_gdb" \
  --min-sample-count 2 \
  -O "$PON_DIR/st20_bf_pon.vcf.gz"
rm -rf "$PON_DIR/pon_gdb"

echo "=== 2. Arm A: Depth-Scaling (500x, 1500x, native) Across ST10 Sample Bf (4 reps) & Sample Ef (4 reps) ==="
for SRR in SRR13209661 SRR13209660 SRR13209649 SRR13209638 SRR13209657 SRR13209656 SRR13209655 SRR13209654; do
  FULL_BAM="$WORKDIR/bams/${SRR}.bam"
  MEAN_CTR=$(samtools depth -a -d 0 -b "$WORKDIR/refs/roc_ctr.bed" "$FULL_BAM" | awk '{s+=$3; n+=1} END {printf "%.2f", s/n}')
  for TIER in 500x 1500x native; do
    OUT="$WORKDIR/baselines/arm_a/${SRR}_${TIER}"
    mkdir -p "$OUT"
    if [ "$TIER" = "native" ]; then
      TBAM="$FULL_BAM"
    else
      TNUM="${TIER%x}"
      SEED_FRAC=$(python3 -c "f=min(0.9999, float($TNUM)/float($MEAN_CTR)); print('42.' + f'{f:.4f}'.split('.')[1])")
      TBAM="$OUT/${SRR}_${TIER}.bam"
      samtools view -@ 4 -b -h -s "$SEED_FRAC" "$FULL_BAM" -o "$TBAM"
      samtools index "$TBAM"
    fi

    # 2A. GATK 4.7.0.0 Mutect2 Tumor-Only + LearnReadOrientationModel + FilterMutectCalls
    gatk Mutect2 -R "$REF_FASTA" -I "$TBAM" -L "$BED_ROC" --native-pair-hmm-threads 4 --f1r2-tar-gz "$OUT/f1r2.tar.gz" -O "$OUT/mutect2_to_raw.vcf.gz"
    gatk LearnReadOrientationModel -I "$OUT/f1r2.tar.gz" -O "$OUT/ob_model.tar.gz"
    gatk FilterMutectCalls -R "$REF_FASTA" -V "$OUT/mutect2_to_raw.vcf.gz" --ob-priors "$OUT/ob_model.tar.gz" -O "$OUT/mutect2_to_filtered.vcf.gz"

    # 2B. GATK 4.7.0.0 Mutect2 + Independent-Lab ST20 Panel of Normals + F1R2 (full native ablation)
    if [ "$TIER" = "native" ]; then
      gatk Mutect2 -R "$REF_FASTA" -I "$TBAM" -L "$BED_ROC" --native-pair-hmm-threads 4 -pon "$PON_DIR/st20_bf_pon.vcf.gz" -O "$OUT/mutect2_pon_raw.vcf.gz"
      gatk FilterMutectCalls -R "$REF_FASTA" -V "$OUT/mutect2_pon_raw.vcf.gz" --ob-priors "$OUT/ob_model.tar.gz" -O "$OUT/mutect2_pon_filtered.vcf.gz"
    fi

    # 2C. VarDictJava 1.8.4 (-f 0.002 low-VAF mode; -f 0.01 default subset evaluated on AF)
    vardict-java -G "$REF_FASTA" -f 0.002 -th 4 -N "$SRR" -b "$TBAM" -c 1 -S 2 -E 3 -g 4 "$BED_ROC" \
      | teststrandbias.R \
      | var2vcf_valid.pl -N "$SRR" -E -f 0.002 \
      | bgzip -c > "$OUT/vardict_f0002.vcf.gz"
    tabix -f -p vcf "$OUT/vardict_f0002.vcf.gz"

    # 2D. LoFreq 2.1.5
    lofreq indelqual --dindel -f "$REF_FASTA" -o "$OUT/dindel.bam" "$TBAM"
    samtools index "$OUT/dindel.bam"
    lofreq call --call-indels -f "$REF_FASTA" -l "$BED_ROC" -o "$OUT/lofreq.vcf" "$OUT/dindel.bam"
    rm -f "$OUT/dindel.bam" "$OUT/dindel.bam.bai"
    bgzip -f "$OUT/lofreq.vcf"
    tabix -f -p vcf "$OUT/lofreq.vcf.gz"

    if [ "$TIER" != "native" ]; then
      rm -f "$TBAM" "${TBAM}.bai"
    fi
  done
done

echo "=== 3. Arm B: Consented NIST GIAB HG002 PMS2/CHEK2/TP53/KRAS Baselines (Novoalign & BWA-MEM Parity) ==="
OUT_B="$WORKDIR/baselines/arm_b"
ILL_BAM="$WORKDIR/raw/arm_b/hg002_arm_b_illumina60x.bam"
gatk Mutect2 -R "$REF_FASTA" -I "$ILL_BAM" -L "$BED_ARM_B" --native-pair-hmm-threads 4 --f1r2-tar-gz "$OUT_B/mutect2_f1r2.tar.gz" -O "$OUT_B/mutect2_unfiltered.vcf.gz"
gatk LearnReadOrientationModel -I "$OUT_B/mutect2_f1r2.tar.gz" -O "$OUT_B/mutect2_read_orientation_model.tar.gz"
gatk FilterMutectCalls -R "$REF_FASTA" -V "$OUT_B/mutect2_unfiltered.vcf.gz" --ob-priors "$OUT_B/mutect2_read_orientation_model.tar.gz" -O "$OUT_B/mutect2_filtered.vcf.gz"
vardict-java -G "$REF_FASTA" -f 0.005 -th 4 -N HG002 -b "$ILL_BAM" -c 1 -S 2 -E 3 -g 4 "$BED_ARM_B" \
  | teststrandbias.R \
  | var2vcf_valid.pl -N HG002 -E -f 0.005 \
  | bgzip -c > "$OUT_B/vardict_f0005.vcf.gz"
tabix -f -p vcf "$OUT_B/vardict_f0005.vcf.gz"
lofreq indelqual --dindel -f "$REF_FASTA" -o "$OUT_B/dindel.bam" "$ILL_BAM"
samtools index "$OUT_B/dindel.bam"
lofreq call --call-indels -f "$REF_FASTA" -l "$BED_ARM_B" -o "$OUT_B/lofreq.vcf" "$OUT_B/dindel.bam"
rm -f "$OUT_B/dindel.bam" "$OUT_B/dindel.bam.bai"
bgzip -f "$OUT_B/lofreq.vcf"
tabix -f -p vcf "$OUT_B/lofreq.vcf.gz"

# 3B. Re-align the identical HG002 Illumina paired reads against full GRCh38 with bwa 0.7.19 mem
OUT_BWA="$WORKDIR/baselines/arm_b_bwamem"
BWA_BAM="$OUT_BWA/hg002_arm_b_bwamem_nc.bam"
samtools collate -@ 4 -O "$ILL_BAM" "$OUT_BWA/collate_tmp" \
  | samtools fastq -@ 4 -0 /dev/null -s /dev/null -n - \
  | bwa mem -t 4 -p -R "@RG\tID:HG002\tSM:HG002\tPL:ILLUMINA" "$REF_FASTA" - \
  | samtools sort -@ 4 -o "$BWA_BAM" -
samtools index "$BWA_BAM"

gatk Mutect2 -R "$REF_FASTA" -I "$BWA_BAM" -L "$BED_ARM_B" --native-pair-hmm-threads 4 --f1r2-tar-gz "$OUT_BWA/mutect2_f1r2.tar.gz" -O "$OUT_BWA/mutect2_unfiltered.vcf.gz"
gatk LearnReadOrientationModel -I "$OUT_BWA/mutect2_f1r2.tar.gz" -O "$OUT_BWA/mutect2_read_orientation_model.tar.gz"
gatk FilterMutectCalls -R "$REF_FASTA" -V "$OUT_BWA/mutect2_unfiltered.vcf.gz" --ob-priors "$OUT_BWA/mutect2_read_orientation_model.tar.gz" -O "$OUT_BWA/mutect2_filtered.vcf.gz"
vardict-java -G "$REF_FASTA" -f 0.005 -th 4 -N HG002 -b "$BWA_BAM" -c 1 -S 2 -E 3 -g 4 "$BED_ARM_B" \
  | teststrandbias.R \
  | var2vcf_valid.pl -N HG002 -E -f 0.005 \
  | bgzip -c > "$OUT_BWA/vardict_f0005.vcf.gz"
tabix -f -p vcf "$OUT_BWA/vardict_f0005.vcf.gz"
lofreq indelqual --dindel -f "$REF_FASTA" -o "$OUT_BWA/dindel.bam" "$BWA_BAM"
samtools index "$OUT_BWA/dindel.bam"
lofreq call --call-indels -f "$REF_FASTA" -l "$BED_ARM_B" -o "$OUT_BWA/lofreq.vcf" "$OUT_BWA/dindel.bam"
rm -f "$OUT_BWA/dindel.bam" "$OUT_BWA/dindel.bam.bai"
bgzip -f "$OUT_BWA/lofreq.vcf"
tabix -f -p vcf "$OUT_BWA/lofreq.vcf.gz"

echo "Baseline execution complete."
