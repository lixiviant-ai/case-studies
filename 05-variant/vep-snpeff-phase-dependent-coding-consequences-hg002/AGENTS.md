# Agent Instructions: HG002 Phase-Dependent Coding Consequences and Paralog Audit

This guide defines exact verification commands, public Lixiviant workflow contracts, and immutable scientific caveats for AI coding agents inspecting or extending this companion repository.

## Public Lixiviant Workflows Exercised

- `variant.annotate` (https://lixiviant.ai/docs/modules/variant/annotate/): Triage unphased heterozygous multi-variant coding pairs (7 of 7 flagged on HG002; 0 of 3 isolated single-variant controls *LRIG2*, *NPPA*, *HMGCL* flagged).
- `sequence.phase-haplotypes.v1` (https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/): Quantify empirical BAM read-level phasing margins across Illumina single-read, Illumina mate-pair, and PacBio HiFi fragments under unit and Phred weights (30 HG002 runs).
- `variant.infer_phase_function` (https://lixiviant.ai/docs/modules/variant/infer-phase-function/): Combine read-backed phase support with functional transcript consequences (*DNAH11*, *CCHCR1*, *OR13C2*).
- `sequence.paralog-molecule-support.v1` (https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/): Bound supported target-locus molecules from empirical BAM `QNAME` edit distances against declared paralog sequences (*FCGR2B*/*FCGR2C*, *KMT2C*, unique positive control *LRIG2*).
- `variant.design_distinguishing_assay` (https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/): Screen thermodynamic primer pairs and off-target paralog amplicons across cfDNA (170 bp cap), FFPE (300 bp cap), and high-molecular-weight DNA (36 runs, including 40-candidate *HYDIN*/*HYDIN2* PSV sweep).

Browse the full public workflow directory at https://lixiviant.ai/workflows and MCP integration setup at https://lixiviant.ai/mcp.

## Deterministic Verification Commands

Run the standalone zero-dependency Python 3 verifier before relying on any derived metric:

```bash
python3 -B verify_haplotype_translation.py
```

Expected exit code is 0 in under 0.1 s with zero `__pycache__` artifacts created. All plotted figure values trace strictly to `results/*.csv` and can be re-rendered via `figures/render_figures.py` with Inter and Source Serif 4 fonts available in `LIXIVIANT_FONT_DIR`.

## Mandatory Scientific Caveats (Do Not Drop or Soften)

1. **Fair upstream baseline credit:** On accurately pre-phased T2T-Q100 v5.0q truth, `bcftools csq 1.25 -p r` rescues 8 of 8 nonsense MNVs (across 7 transcripts; *LILRB3* carries codons 205 and 350) and 3 of 3 frame-restoring indel pairs (*SON*, *SLAIN1*, *NPIPB13*). Its four-way trade-off (default exit 255 abort, `-p s` pure-CDS drop of 60.16% on DeepVariant and 64.05% on GATK4 plus 309 DeepVariant and 358 GATK4 stripped splice-boundary heterozygotes, `-p a`/`-p m`/`-p R` phantom *CCHCR1* `p.Arg506*`, and `-l` single-record revert) and `VEP haplo`'s phasing prerequisite apply specifically on unphased short-read VCFs.
2. **Distinct-transcript denominator parity:** Report 217 MNV instances (213 codons) across 123 of 4,930 distinct multi-variant transcripts (2.49%; *MUC4* 41 of 217, *HLA-* 24 of 217; inside v5.0q BED: 123 instances and 122 codons across 93 distinct transcripts, 0 *MUC4*, 16 *HLA-*), and 18 true-*trans* pairs across 11 of 4,930 distinct transcripts (0.223%; 6 pairs in 6 BED transcripts). Never divide event counts by transcript counts.
3. **Current `variant.annotate` scope limits:** Live `variant.annotate` runs currently emit per-allele rows on homozygous 1/1 multi-variant exons (*SON*, *SLAIN1*, *SLC35G6*) without collapsing them into one haplotype consequence, evaluate *OR13C2* *cis* labeling via mod-3 indel length without checking the intervening codon-120 stop, and raise a compound-het flag on phased `GT:PS` *cis* pairs.
4. **Declared paralog atlas boundary and single-genome scope:** *KMT2C* origin bounds (28 to 29 optimal, 8 to 31 at +31 excess-edit slack against GRCh38 `chr21`) reflect that pericentromeric *KMT2CP* is collapsed in GRCh38 (*KMT2C*-masked HiFi shows 42 of 42 MAPQ 60 reference reads). Note *NPIPB13* (1,097 codons from the deletion pair alone vs. 933/1,120 full hap0/hap1) and *GOLGA6L2* (859 codons from the indel triple alone vs. 873 full) when reporting indel protein lengths. All HG002 counts measure one diploid individual and do not estimate population frequencies.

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
- **Primary Dataset & License:** NIST GIAB HG002 T2T-Q100 v5.0q, GIAB v4.2.1, and CMRG v1.00 (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, DOI https://doi.org/10.18434/mds2-2475, CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/)
