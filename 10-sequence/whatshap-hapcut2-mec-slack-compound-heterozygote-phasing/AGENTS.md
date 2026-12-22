# AGENTS.md: Operational Guide for Automated Coding Agents

This directory holds the frozen sanitized tables, read-allele fragment matrices, figure sources, and zero-dependency verifier for the NIST GIAB `HG002` compound-heterozygote MEC slack phasing audit.

## Verified Entry Points

1. **Run the standalone verifier first (under 3 seconds, Python 3 stdlib only):**
   ```bash
   python3 -B verify_mec_slack.py
   ```
   Pass `-B` so Python writes no `__pycache__/` directory inside this folder; `verify_mec_slack.py` checks exact file coverage against `sha256_manifest.json`.
2. **Generate documented Lixiviant request payloads from frozen matrices:**
   ```bash
   python3 -B run_lixiviant_audit.py --locus KCNH2_illumina30x_pq100_cut --mode unit --slack 1 --dry-run
   ```
3. **Re-render dark-plate figures (optional, requires Inter and Source Serif 4 fonts via `LIXIVIANT_FONT_DIR`):**
   ```bash
   python3 -B figures/render_figures.py
   ```

## Public Lixiviant Workflows Used

- **`sequence.phase-haplotypes.v1`** ([documentation](https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/)): Exact diploid MEC/WMEC phasing with per-pair `flip_margin`, optional near-optimal spectrum counts, and explicit `scope_refused` reporting on dense multi-kilobase components exceeding declared exact limits (up to 2,048 sites, 25,000 fragments, 512 pairs).
- **`sequence.design-phasing-panel.v1`** ([documentation](https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/)): Minimum-cost fault-tolerant phasing amplicon design enforcing `GRCh38` 20-bp flank GC%, homopolymer, and Marmur-Doty / Wallace Tm screening across specimen regimes (standard HMW DNA, strict primer Tm, fragmented 300-bp FFPE).

## Scope Rules for Downstream Agents

- **Separate all three truth strata:** Never present pooled 104-gene Illumina `HapCUT2` ratios without showing the `T2T == CMRG` consensus stratum and the non-`MUC1` stratum side by side. `T2T-HG002-Q100 v5.0q` agrees with `CMRG v1.00` on 2,847/2,847 non-`MUC1` PS-connected pairs (2,848/2,848 total non-`MUC1`), while all 50 truth disagreements sit inside the `MUC1` VNTR (3,148/3,198 PS-connected overall).
- **Report physical cut/site clusters beside pair counts:** The 93/199 fragile unit Illumina `HapCUT2` pairs stamped PQ = 100 arise from 4 single-read cuts (90 in `FLG` Q26 15×6 + `KCNH2` + `KNG1` + `NACA`). All 15 switch errors among the 19 T2T-scored 9.44× HiFi fragile pairs arise from 1 `DSPP` indel (`chr4:87,616,145`, PQ = 24).
- **Respect `scope_refused` and matrix boundaries:** Never coerce `scope_refused` genes (6 Illumina `WhatsHap`, 5 Illumina `HapCUT2`, 30 to 50 across HiFi arms and callers) to margin 0. Keep alignment QC active for coherent extraction bias (`GP1BA` 78-bp deletion at margin 2 reads / 62 Phred, locked under the > 60 Phred true-Phred threshold; `DSPP` repeats), and validate oligo nearest-neighbor Tm and dimers beyond Marmur-Doty ±2 to 3 °C screening.
- **Clinical inheritance precision:** `KCNH2` is autosomal dominant in `ACMG SF v3.2`; frame its phasing around dual-variant, modifier, or severe biallelic LQTS2 interpretation.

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
