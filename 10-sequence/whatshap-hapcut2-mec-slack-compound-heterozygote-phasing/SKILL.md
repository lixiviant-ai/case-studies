---
name: compound-het-mec-slack-phasing-audit
description: >-
  Audit connected PS phase blocks from WhatsHap, HapCUT2, or LongPhase for
  single-read or narrow Phred MEC cuts, separate PQ = 100 mismatch quality from
  joint block-inversion margins, and design targeted GRCh38 confirmation panels.
---

# Skill: Compound-Heterozygote MEC Slack Phasing Audit

Use this workflow when a read-backed phaser (`WhatsHap`, `HapCUT2`, or `LongPhase`) assigns two clinically relevant heterozygous variants to the same `PS` block and you need to verify whether that *cis* or *trans* call survives a 1-read or 1-to-30 Phred perturbation.

## Step 1: Extract Clean Read-Allele Matrices

1. Confirm the input VCF holds strictly unphased `0/1 GT` calls so no prior haplotype leaks into read-backed phasing.
2. Slice the target gene window from indexed BAM/CRAM (`samtools 1.21`) and extract the fragment-by-site allele matrix using either `sequence-prep phase` (local BAM/VCF slicer documented at https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/) or `extractHAIRS --indels 1 --mmq 20 --mbq 13` (adding `--pacbio 1` for HiFi reads).
3. Keep both unit weights (1 per allele observation) and true BAM Phred weights (Q13 to Q93). Raw read counts catch single-molecule cuts (`KCNH2`, `FLG`, `NACA`); true Phred weights catch asymmetric noisy-vs-clean splits (`DSPP` `chr4:87,616,145`, where 12 Q21 reads oppose 3 Q76 reads).

## Step 2: Run Exact MEC Slack Audits (`sequence.phase-haplotypes.v1`)

Submit the fragment matrix to [`sequence.phase-haplotypes.v1`](https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/) (via REST API or [`@lixiviant/mcp`](https://lixiviant.ai/mcp)):

1. Query every coding and canonical-splice variant pair inside the `PS` block at unit slack 1 and 2, and at Phred slack 30 and 60.
2. Inspect per-pair `flip_margin` alongside the optional near-optimal `spectrum`:
   - Margin 0: Exact tie (unresolvable in the read matrix).
   - Margin 1 read or 1 to 30 Phred: Fragile cut. Do not trust `FORMAT/PQ` = 100 from `HapCUT2` default mode, which reflects single-variant `mismatch_quality` (column 11) while leaving `switch_quality` (column 10) unpopulated.
   - Margin above 2 reads (unit mode) and above 60 Phred (true-Phred mode): Matrix-locked call (still subject to upstream alignment QC in repeat or large-indel regions such as `GP1BA` and `DSPP`).
   - `scope_refused`: Component exceeds declared exact component limits; escalate to alignment inspection or longer reads rather than coercing to margin 0.
3. For small sanity checks (at most 16 sites or at most 16 reads), cross-check directly with `verify_mec_slack.py` or `run_lixiviant_audit.py`.

## Step 3: Route Fragile Bridges to Confirmation Panels (`sequence.design-phasing-panel.v1`)

For every fragile pair that alters a clinical or pharmacogenomic interpretation, submit the unresolved linkage gap and local `GRCh38` reference slice to [`sequence.design-phasing-panel.v1`](https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/):

1. Declare specimen fragment-length ceiling (for example standard HMW DNA vs. fragmented 300-bp FFPE) and 20-bp flank GC%, homopolymer, Tm, and ΔTm bounds.
2. Review excluded candidates (such as the 85.0% GC flank excluded on `CYP2D6` before selecting the 892-bp amplicon at 4 relative cost units) and accept explicit unresolvable outcomes on fragmented FFPE DNA rather than ordering non-bridging PCRs.
3. Validate selected primer pairs with nearest-neighbor salt-corrected Tm, dimer, hairpin, and off-target checks before oligo synthesis (Marmur-Doty / Wallace screening accuracy is ±2 to 3 °C).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/whatshap-hapcut2-mec-slack-compound-heterozygote-phasing/
- **Lixiviant Workflows:**
  - `sequence.phase-haplotypes.v1`: https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - `sequence.design-phasing-panel.v1`: https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/
- **Related Analysis & Platform:**
  - Callset equivalence & unbridged phasing gaps (`HG002`): https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/
  - Workflow catalog: https://lixiviant.ai/workflows
  - MCP server: https://lixiviant.ai/mcp
  - Companion repository: https://github.com/lixiviant-ai/case-studies/tree/main/10-sequence/whatshap-hapcut2-mec-slack-compound-heterozygote-phasing
- **Upstream Baseline Tools:** `WhatsHap` 2.8 (https://pypi.org/project/whatshap/2.8/, MIT), `HapCUT2` v1.3.4 (https://github.com/vibansal/HapCUT2/releases/tag/v1.3.4, BSD-2-Clause), `LongPhase` v2.1.2 (https://github.com/twolinin/longphase/releases/tag/v2.1.2, GPL-3.0), `SAMtools / BCFtools` 1.21 (https://github.com/samtools/samtools, MIT)
- **Primary Dataset & License:** NIST GIAB `HG002` `GRCh38` (`NISTv4.2.1` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/, `CMRG v1.00` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/, DOI https://doi.org/10.18434/mds2-2475, `T2T-HG002-Q100 v5.0q` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz, CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/)
