# Agent Guidance: Auditing Short-Read Isoform Differential Expression Calls

This folder documents and verifies why confident transcript-level differential expression calls from short-read RNA-seq (`Salmon` + `tximport` + `DESeq2` and bootstrap-aware `Swish`) can reverse fold-change direction relative to matched full-length long reads during divergent isoform switches, and shows how autonomous bioinformatics agents should screen isoform shortlists before triggering downstream validation.

## Practical Rules for Agents Running Transcript-Level Short-Read RNA-seq

1. **Do not treat tiny `DESeq2` `padj` or `Swish` `qvalue` values as evidence of isoform fold-change sign.**
   On ENCODE LRGASP `H1-hESC` vs. `H1-DE` triplicates, `KAT7` isoform `ENST00000424009.6` receives `DESeq2` log2FC = -1.02 (padj = 3.1 × 10⁻¹⁴) and `Swish` log2FC = -1.02 (q = 7.5 × 10⁻⁷, 30 Salmon bootstraps) even though 0 of 14,952 compatible Illumina fragments map uniquely to it. Matched PacBio Sequel II reads from the exact same RNA aliquots show the isoform rising (+0.82 log2FC; 14 → 42 exact 13-intron molecules; isoform share 6.3% → 19.3%).
2. **Distinguish statistical resampling from structural identifiability.**
   Bootstrap resampling (`Swish`) propagates inferential uncertainty around `Salmon`'s shared-exon allocation weights, reducing reversal rates overall (0.97% vs. 1.35% for sign-resolved calls), but cannot eliminate structural ties when every read class containing a target transcript is shared with differently regulated siblings.
3. **Check whether a locus is a divergent isoform switch before citing isoform-level direction.**
   Co-regulated isoforms tend to preserve sign even without unique reads. Reversals concentrate where a target isoform moves opposite to its dominant overlapping sibling (`KAT7`, `TPM1`).
4. **Always dump equivalence classes during `Salmon quant`.**
   Pass `--dumpEqWeights` (or `--dumpEq`) when running `Salmon` so full equivalence-class structures are available directly for downstream identifiability auditing without re-quantifying FASTQs.
5. **Triage validation spend instead of long-read sequencing everything.**
   In the LRGASP benchmark, 74.7% (3,403 / 4,554) of confident `DESeq2` calls were sign-resolved from short reads alone (98.65% PacBio match; 99.03% with `Swish`). Only the 25.3% sign-unresolved minority requires triage into targeted splice-junction/exon assays (217 calls, e.g., `GNAS`) versus multi-intron phasing assays (`KAT7`).

## Local Verification & Public Lixiviant Workflows

- **Offline checks on this benchmark (`03-expression/short-read-isoform-sign-reversals`):**
  - Run `Rscript verify_kat7_tie.R` (base R only, zero external packages) to verify both opposite-sign `KAT7` allocations fit all 20 equivalence-class count envelopes (max violation = 4.650e-10).
  - Run `python3 validate_longread_groundtruth.py --audit-csv summary_isoform_audit.csv` to recompute the 2,668-call PacBio calibration table.
- **Public Lixiviant workflow for user cohorts:**
  - `expression.isoform` (`https://lixiviant.ai/docs/modules/expression/isoform/`) — Ingests unmodified Salmon `eq_classes.txt(.gz)` + `quant.sf(.gz)` + optional `gtf` or a multi-replicate `salmon_cohort` `.tar`/`.tar.gz` archive + `metadata` TSV (up to 500,000 transcripts, 5,000,000 equivalence classes, 128 samples in one run). Emits `isoform_risk_report.tsv` and targeted `validation_panel.bed` coordinates. See `lixiviant_request.json` and `sample_metadata_example.tsv` for a ready-to-adapt configuration.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/short-read-isoform-sign-reversals/
- **Lixiviant Workflows:**
  - `expression.isoform`: https://lixiviant.ai/docs/modules/expression/isoform/
- **Upstream Baseline Tools:** `Salmon` v1.10.1 frozen / v2.14.0 latest (`https://github.com/COMBINE-lab/salmon`), `tximport` v1.26.1 frozen / v1.42.0 latest (`https://bioconductor.org/packages/tximport`), `DESeq2` v1.38.3 frozen / v1.54.2 latest (`https://bioconductor.org/packages/DESeq2`), `fishpond` (`Swish`) v2.4.1 frozen / v2.20.0 latest (`https://bioconductor.org/packages/fishpond`), `minimap2` v2.24-r1122 (`https://github.com/lh3/minimap2`)
- **Primary Dataset & License:** Pardo-Palacios et al. (2024), ENCODE LRGASP `ENCSR588EJX`, `ENCSR266XAJ`, `ENCSR271KEJ`, `ENCSR127HKN` (`https://www.encodeproject.org/experiments/ENCSR588EJX/`, DOI `https://doi.org/10.1038/s41592-024-02298-3`, ENCODE External Data Use Policy `https://www.encodeproject.org/about/data-use-policy/`)
