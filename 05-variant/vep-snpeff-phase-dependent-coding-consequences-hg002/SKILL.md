---
name: vep-snpeff-phase-dependent-coding-consequences-hg002
description: >-
  Reproducible skill for auditing phase-dependent coding variants (same-codon
  MNVs, compensatory frameshift indels, true-trans codon pairs) and segmental-duplication
  paralog false positives on GRCh38 MANE Select v1.5 using current VEP, SnpEff,
  bcftools csq baselines and live Lixiviant variant and sequence workflows.
---

# Skill: Phase-Dependent Coding Consequence and Paralog Audit

Apply this workflow whenever a clinical or research short-read VCF contains multiple coding variants in the same exon or calls a high-impact coding variant inside a segmental duplication.

## Step-by-Step Decision Procedure

1. **Lock one shared transcript model:** Filter MANE Release 1.5 (https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz) to primary assembly mod-3 coding transcripts (19,228 MANE Select v1.5 transcripts on GRCh38) so Ensembl VEP 116.3, SnpEff 5.4c, and bcftools csq 1.25 evaluate identical coordinates.
2. **Triage unphased multi-variant exons with `variant.annotate`:** Run `variant.annotate` (https://lixiviant.ai/docs/modules/variant/annotate/) to flag unphased heterozygous multi-variant pairs (7 of 7 flagged on HG002; 0 of 3 false flags on isolated single-variant controls *LRIG2*, *NPPA*, *HMGCL*). Account for current scope boundaries: homozygous 1/1 multi-variant exons (*SON*, *SLAIN1*, *SLC35G6*) still emit per-allele rows, *OR13C2* *cis* labeling checks mod-3 indel length without testing the intervening codon-120 premature stop, and phased `GT:PS` *cis* pairs still raise a compound-het flag.
3. **Avoid blind unphased `bcftools csq` flags:** Credit `bcftools csq 1.25 -p r` on pre-phased diploid VCFs (8 of 8 nonsense MNVs across 7 transcripts, as *LILRB3* carries two, and 3 of 3 frame-restoring indel pairs rescued on T2T-Q100 v5.0q). On unphased short-read VCFs, default mode aborts (exit code 255); avoid `-p s` (drops 60.16% of DeepVariant and 64.05% of GATK4 pure-CDS rows and strips 309 DeepVariant and 358 GATK4 splice-boundary heterozygotes), `-p a`/`-p m`/`-p R` (fabricates phantom *CCHCR1* `p.Arg506*`), and `-l` (reverts to single-row VEP/SnpEff errors).
4. **Resolve physical phase from empirical BAM fragments:** Run `sequence.phase-haplotypes.v1` (https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/) and `variant.infer_phase_function` (https://lixiviant.ai/docs/modules/variant/infer-phase-function/) on BAM alignments to separate locked *cis* rescues (*DNAH11* margin 49), locked *trans* pairs (*CCHCR1* 0 *cis* / 42 *trans* Illumina, 33 *trans* HiFi), and unbridged spans (*OR13C2* 0 single-read, 6 mate-pair, 55 HiFi).
5. **Bound paralog molecule origin from empirical edit distances:** Run `sequence.paralog-molecule-support.v1` (https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/) against every relevant paralog copy in the declared atlas (*FCGR2B* vs. *FCGR2C*: 0 to 10 ref, 0 to 0 HG002 alt; *LRIG2* unique control: 62 to 62). Include unrepresented decoy copies where GRCh38 collapses pericentromeric paralogs (as shown on *KMT2C*/*KMT2CP*, 28 to 29 vs. chr21 alone despite 42 of 42 MAPQ 60 HiFi REF).
6. **Screen physical amplicon feasibility by specimen DNA cap:** Run `variant.design_distinguishing_assay` (https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/) across cfDNA (170 bp), FFPE (300 bp), and high-molecular-weight DNA to determine whether targeted PCR (*DNAH11* all tiers; *OR13C2* and *FCGR2B*/*FCGR2C* HMW DNA only) or targeted long-read sequencing (*HYDIN*/*HYDIN2*, 0 of 40 PSV candidates feasible) is required.
7. **Verify locally before reporting:** Execute `python3 -B verify_haplotype_translation.py` to confirm all 14 translated loci, distinct-transcript counts (217 MNVs in 123 of 4,930 transcripts; 18 true-*trans* pairs in 11 of 4,930; 7 compensatory indel transcripts including *NPIPB13* and *GOLGA6L2* full-haplotype notes), and SHA-256 digests. All counts reflect single-genome HG002 measurements rather than population frequencies.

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
