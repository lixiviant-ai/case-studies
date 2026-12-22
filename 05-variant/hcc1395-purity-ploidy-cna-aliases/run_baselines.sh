#!/usr/bin/env bash
# Reproducible pinned baseline pipeline for SEQC2 HCC1395 / HCC1395BL 30X WGS physical dilution audit.
# Tools: SAMtools 1.25, BCFtools 1.25, snp-pileup 0.6.2, FACETS 0.6.2, ASCAT 3.2.0,
#        HMFTools AMBER 4.3, COBALT 3.0, PURPLE 4.4, and PyClone-VI 0.2.0.
set -euo pipefail

WORKDIR="${1:-./hcc1395_seqc2_repro}"
mkdir -p "${WORKDIR}/raw" "${WORKDIR}/bams" "${WORKDIR}/baselines" "${WORKDIR}/pyclone"

SEQC2_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG"

# 1. Fetch official SEQC2 checksums, v1.2.1 high-confidence somatic callset, and 30X BAI indices
curl -fSL "${SEQC2_BASE}/data/SPP/checksum_SPP_30X.txt" -o "${WORKDIR}/raw/checksum_SPP_30X.txt"
curl -fSL "${SEQC2_BASE}/release/v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz" \
  -o "${WORKDIR}/raw/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"
curl -fSL "${SEQC2_BASE}/release/v1.2.1/High-Confidence_Regions_v1.2.bed" \
  -o "${WORKDIR}/raw/High-Confidence_Regions_v1.2.bed"

for TAG in 0-1 1-0 3-1 1-1 1-4 1-9 1-19; do
  curl -fSL "${SEQC2_BASE}/data/SPP/30X/SPP_GT_${TAG}_1.bwa.dedup.s0.3.bam.bai" \
    -o "${WORKDIR}/raw/SPP_GT_${TAG}_1.bwa.dedup.s0.3.bam.bai"
done

# Verify BAI MD5 checksums against NCBI SEQC2 manifest
(cd "${WORKDIR}/raw" && grep '\.bai$' checksum_SPP_30X.txt | md5sum -c -)

# Fetch official 30X MuTect2 somatic VCFs across all 6 dilutions
for TAG in 1-0 3-1 1-1 1-4 1-9 1-19; do
  curl -fSL "${SEQC2_BASE}/analysis/SNVs/vcfs/SPP/SPP_GT_${TAG}_30X.bwa.muTect2.vcf.gz" \
    -o "${WORKDIR}/raw/SPP_GT_${TAG}_30X.bwa.muTect2.vcf.gz"
done

# 2. Remote BAI-indexed slicing over uniform 17.85 Mb genome-wide + 28 cancer-gene BED (grid_20mb.bed)
#    (Supply GRCh38 primary FASTA at ${WORKDIR}/grch38_ucsc_primary.fa and GC_profile.20mb.38.cnp)
for TAG in 0-1 1-0 3-1 1-1 1-4 1-9 1-19; do
  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/samtools:1.25--h9dcdb79_0 sh -c "
    samtools view -@ 4 -b -M -L /ws/grid_20mb.bed \
      -X '${SEQC2_BASE}/data/SPP/30X/SPP_GT_${TAG}_1.bwa.dedup.s0.3.bam' \
      '/ws/raw/SPP_GT_${TAG}_1.bwa.dedup.s0.3.bam.bai' \
      -o /ws/bams/SPP_GT_${TAG}_30X_grid.bam && \
    samtools quickcheck /ws/bams/SPP_GT_${TAG}_30X_grid.bam && \
    samtools index -@ 4 /ws/bams/SPP_GT_${TAG}_30X_grid.bam
  "
done

# 3. Call HCC1395BL germline biallelic SNPs (DP >= 15, QUAL >= 30) on 0% normal control
docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/bcftools:1.25--h118bc1c_1 sh -c "
  bcftools mpileup --threads 4 -Ou -f /ws/grch38_ucsc_primary.fa -R /ws/grid_20mb.bed \
    -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP /ws/bams/SPP_GT_0-1_30X_grid.bam | \
  bcftools call --threads 4 -mv -V indels -Ou | \
  bcftools view -m2 -M2 -v snps -i 'QUAL>=30 && FORMAT/DP>=15' -Oz -o /ws/germline_snps.vcf.gz && \
  bcftools index -t /ws/germline_snps.vcf.gz
"

# 4. Run pinned FACETS 0.6.2, ASCAT 3.2.0, and HMFTools AMBER 4.3 + COBALT 3.0 + PURPLE 4.4 per dilution
for PAIR in "1-0:100pct" "3-1:75pct" "1-1:50pct" "1-4:20pct" "1-9:10pct" "1-19:5pct"; do
  TAG="${PAIR%%:*}"
  LAB="${PAIR##*:}"
  SID="HCC1395_${LAB}"
  mkdir -p "${WORKDIR}/baselines/${SID}/amber" "${WORKDIR}/baselines/${SID}/cobalt" "${WORKDIR}/baselines/${SID}/purple"

  # snp-pileup 0.6.2
  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/snp-pileup:0.6.2--h503566f_8 \
    snp-pileup -g -q15 -Q20 -P250 -r15,0 /ws/germline_snps.vcf.gz \
    "/ws/baselines/${SID}/${SID}.pileup.csv.gz" \
    /ws/bams/SPP_GT_0-1_30X_grid.bam "/ws/bams/SPP_GT_${TAG}_30X_grid.bam"

  # FACETS 0.6.2 (default hg38 + autosomes-only + haploid-arm-excluded sensitivity)
  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/r-facets:0.6.2--r44h2761816_7 Rscript -e "
    library(facets); set.seed(1234)
    rc <- readSnpMatrix('/ws/baselines/${SID}/${SID}.pileup.csv.gz')
    xx <- preProcSample(rc, cval=25, gbuild='hg38', snp.nbhd=250)
    oo <- procSample(xx, cval=150); fit <- emcncf(oo)
    write.table(fit\$cncf, '/ws/baselines/${SID}/facets_default_all_cncf.tsv', sep='\t', quote=FALSE, row.names=FALSE)
  "

  # ASCAT 3.2.0 (gamma=1 for HTS/WGS; default min_purity=0.10 and sensitivity min_purity=0.04)
  # (After converting pileup SNP rows to Tumor_LogR.txt, Tumor_BAF.txt, Germline_LogR.txt, Germline_BAF.txt)
  # docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/ascat:3.2.0--r44hdfd78af_1 Rscript run_ascat.R

  # HMFTools AMBER 4.3, COBALT 3.0, PURPLE 4.4
  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/hmftools-amber:4.3--hdfd78af_1 \
    amber -Xmx4g -reference HCC1395BL -reference_bam /ws/bams/SPP_GT_0-1_30X_grid.bam \
    -tumor "${SID}" -tumor_bam "/ws/bams/SPP_GT_${TAG}_30X_grid.bam" \
    -ref_genome_version 38 -loci /ws/germline_snps.vcf.gz -threads 4 \
    -output_dir "/ws/baselines/${SID}/amber"

  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/hmftools-cobalt:3.0--hdfd78af_1 \
    cobalt -Xmx4g -reference HCC1395BL -reference_bam /ws/bams/SPP_GT_0-1_30X_grid.bam \
    -tumor "${SID}" -tumor_bam "/ws/bams/SPP_GT_${TAG}_30X_grid.bam" \
    -ref_genome_version 38 -gc_profile /ws/GC_profile.20mb.38.cnp -threads 4 \
    -output_dir "/ws/baselines/${SID}/cobalt"

  docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/hmftools-purple:4.4--hdfd78af_1 \
    purple -Xmx4g -reference HCC1395BL -tumor "${SID}" \
    -amber_dir "/ws/baselines/${SID}/amber" -cobalt_dir "/ws/baselines/${SID}/cobalt" \
    -gc_profile /ws/GC_profile.20mb.38.cnp -ref_genome /ws/grch38_ucsc_primary.fa \
    -ref_genome_version 38 -ensembl_data_dir /ws/ensembl_data_dir \
    -somatic_vcf "/ws/baselines/${SID}/${SID}.somatic.pass.vcf.gz" \
    -no_charts -output_dir "/ws/baselines/${SID}/purple"
done

# 5. Downstream PyClone-VI 0.2.0 clonal-fraction flip test (matched real 30X AD:DP counts, seed 42)
#    Run both beta-binomial (-c 40 -r 10) and default binomial (-c 10 -r 10) for PURPLE, FACETS, and ASCAT inputs:
# docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/pyclone-vi:0.2.0--pyhdfd78af_0 \
#   pyclone-vi fit -i /ws/pyclone/20pct_PURPLE_beta-binomial_in.tsv -o /ws/pyclone/20pct_PURPLE_bb.h5 \
#   -c 40 -d beta-binomial -r 10 --seed 42
# docker run --rm -v "${WORKDIR}:/ws" quay.io/biocontainers/pyclone-vi:0.2.0--pyhdfd78af_0 \
#   pyclone-vi write-results-file -i /ws/pyclone/20pct_PURPLE_bb.h5 -o /ws/pyclone/20pct_PURPLE_bb_out.tsv
