#!/usr/bin/env bash
# Fetch open-access public benchmark datasets for Arm A (FDA SEQC2 SRP296025)
# and Arm B (NIST GIAB HG002 / NA24385 GRCh38 HTTP-range slices).
# License: SEQC2 Figshare assets are CC BY 4.0; SRP296025 and NIST GIAB HG002 are public open-access.
set -euo pipefail

WORKDIR="${1:-./work}"
mkdir -p "$WORKDIR/refs/seqc2" "$WORKDIR/raw/arm_a_sra" "$WORKDIR/raw/arm_b"

echo "=== 1. Download FDA SEQC2 Figshare Truth Intervals & Panel BEDs (CC BY 4.0) ==="
# Figshare 10.6084/m9.figshare.19092086 (Gong et al., Sci. Data 2022)
# Figshare 10.6084/m9.figshare.13511829 (Deveson et al., Nat. Biotechnol. 2021)
SEQC2_DIR="$WORKDIR/refs/seqc2"
curl -sSL "https://api.figshare.com/v2/articles/19092086" -o "$SEQC2_DIR/figshare_19092086.json"
curl -sSL "https://api.figshare.com/v2/articles/13511829" -o "$SEQC2_DIR/figshare_13511829.json"

python3 - "$SEQC2_DIR" <<'PY'
import json, os, sys, urllib.request
d = sys.argv[1]
want = {
    'Panel_BED_files.zip',
    'CTR_hg38.bed.gz',
    'KnownNegatives_hg38.bed.gz',
    'KnownPositives_hg19ToHg38.vcf.gz',
    'README_KnownPositive_hg19ToHg38.txt',
}
for meta_fn in ('figshare_19092086.json', 'figshare_13511829.json'):
    meta = json.load(open(os.path.join(d, meta_fn)))
    for fobj in meta.get('files', []):
        name = fobj['name']
        if name in want:
            out = os.path.join(d, name)
            if not os.path.exists(out):
                print(f"Downloading {name} ({fobj['size']:,} B) ...")
                urllib.request.urlretrieve(fobj['download_url'], out)
PY
unzip -oq "$SEQC2_DIR/Panel_BED_files.zip" -d "$SEQC2_DIR/panel_beds"

echo "=== 2. Download Selected SRP296025 Roche AVENIO (ROC2) ctDNA Runs from NCBI Open Data S3 ==="
# 4 technical replicates ST10 Sample Bf (25 ng, 0% tumor negative background)
# 4 technical replicates ST10 Sample Ef (25 ng, LBx-low ~0.5%-2.5% VAF)
# 4 technical replicates independent-lab ST20 Sample Bf (25 ng, leak-free Panel of Normals)
# 2 technical replicates ST10 Sample EfIS (50 ng, same-library internal standards)
RUNS=(
  SRR13209661 SRR13209660 SRR13209649 SRR13209638
  SRR13209657 SRR13209656 SRR13209655 SRR13209654
  SRR13209644 SRR13209643 SRR13209642 SRR13209641
  SRR13209653 SRR13209652
)
for SRR in "${RUNS[@]}"; do
  OUT_SRA="$WORKDIR/raw/arm_a_sra/${SRR}.sra"
  if [ ! -f "$OUT_SRA" ]; then
    echo "Fetching ${SRR} from NCBI Open Data S3 ..."
    curl -sSL --retry 3 "https://sra-pub-run-odp.s3.amazonaws.com/sra/${SRR}/${SRR}" -o "$OUT_SRA"
  fi
done

echo "=== 3. HTTP-Range Slice Consented NIST GIAB HG002 (NA24385, GRCh38) Arm B Loci ==="
cat <<'EOF' > "$WORKDIR/refs/arm_b_regions.bed"
chr7	5965000	6015000	PMS2
chr7	6730000	6785000	PMS2CL
chr12	25200000	25256000	KRAS
chr17	7663000	7693000	TP53
chr22	28682000	28747000	CHEK2
EOF

V5_VCF="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz"
V5_BED="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed"
CMRG_VCF="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
ILL_BAM="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam"
HIFI_BAM="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam"

bcftools view -R "$WORKDIR/refs/arm_b_regions.bed" -Oz -o "$WORKDIR/raw/arm_b/hg002_arm_b_t2t_v5.0q.vcf.gz" "$V5_VCF"
tabix -f -p vcf "$WORKDIR/raw/arm_b/hg002_arm_b_t2t_v5.0q.vcf.gz"
bcftools view -R "$WORKDIR/refs/arm_b_regions.bed" -Oz -o "$WORKDIR/raw/arm_b/hg002_arm_b_cmrg_v1.00.vcf.gz" "$CMRG_VCF"
tabix -f -p vcf "$WORKDIR/raw/arm_b/hg002_arm_b_cmrg_v1.00.vcf.gz"
curl -sSL "$V5_BED" | awk '($1=="chr7" && $3>=5960000 && $2<=6790000) || ($1=="chr12" && $3>=25195000 && $2<=25260000) || ($1=="chr17" && $3>=7660000 && $2<=7695000) || ($1=="chr22" && $3>=28680000 && $2<=28750000)' > "$WORKDIR/raw/arm_b/hg002_arm_b_t2t_v5.0q.benchmark.bed"

samtools view -@ 4 -b -h -M -L "$WORKDIR/refs/arm_b_regions.bed" "$ILL_BAM" | samtools sort -@ 4 -o "$WORKDIR/raw/arm_b/hg002_arm_b_illumina60x.bam" -
samtools index "$WORKDIR/raw/arm_b/hg002_arm_b_illumina60x.bam"
samtools view -@ 4 -b -h -M -L "$WORKDIR/refs/arm_b_regions.bed" "$HIFI_BAM" | samtools sort -@ 4 -o "$WORKDIR/raw/arm_b/hg002_arm_b_hifi48x.bam" -
samtools index "$WORKDIR/raw/arm_b/hg002_arm_b_hifi48x.bam"

echo "Public data fetch complete in $WORKDIR"
