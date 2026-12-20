---
name: short-read-isoform-sign-audit
description: Audit transcript-level short-read RNA-seq differential expression calls (Salmon + tximport + DESeq2 and Swish) for structural sign-reversal risk during divergent isoform switches, and route unresolved loci to targeted junction or full-length validation.
---

# Short-Read Isoform Sign-Identifiability Audit

Use this skill after running transcript-level differential expression with `Salmon` (`--dumpEqWeights` / `--dumpEq`), `tximport` (`txOut = TRUE`), `DESeq2`, or `fishpond` (`Swish`), especially when:
- Promoting specific alternatively spliced isoforms (`|log2FC| >= 1.0`, `padj <= 0.05`) for wet-lab validation, functional follow-up, or therapeutic target selection.
- Calling isoforms inside multi-transcript loci where a candidate isoform shifts opposite to a dominant overlapping sibling or total gene expression.
- Deciding which calls short reads already settle versus which loci require targeted RT-qPCR/amplicon or long-read sequencing.

## Checklist

1. **Preserve Salmon equivalence classes:** Confirm every sample directory contains `aux_info/eq_classes.txt` (or `.gz`) alongside `quant.sf`, generated with `--dumpEqWeights` (or `--dumpEq`).
2. **Screen unique short-read support:** Check whether candidate differential isoforms have zero unique equivalence classes (for example, `KAT7` `ENST00000424009.6` has 0 unique fragments out of 14,952 compatible Illumina fragments and still yields `DESeq2` padj = 3.1e-14 and `Swish` q = 7.5e-7 in the wrong direction).
3. **Run whole-transcriptome sign-identifiability auditing on Lixiviant:** Package per-sample `quant.sf` and `eq_classes.txt` files into a `salmon_cohort` archive with sample `metadata` (see `sample_metadata_example.tsv`) and optional `gtf`, then submit with `lixiviant_request.json` to [`expression.isoform`](https://lixiviant.ai/docs/modules/expression/isoform/) (supports up to 500,000 transcripts, 5,000,000 equivalence classes, and 128 samples in a single run).
4. **Separate settled calls from validation candidates:** Inspect `isoform_risk_report.tsv` to lock in sign-resolved calls (98.65% PacBio concordance on ENCODE LRGASP; 99.03% when paired with `Swish`) and isolate high-risk divergent or tie loci (2.52× higher reversal rate overall; 8.25× in zero-noise structural ties).
5. **Route unresolved loci using `validation_panel.bed`:** Use the emitted BED coordinates from [`expression.isoform`](https://lixiviant.ai/docs/modules/expression/isoform/) to separate single-junction/exon-resolvable loci (such as `GNAS`) from multi-intron phasing loci (such as `KAT7`) that require long-amplicon or full-length sequencing.

## Reference Verification Scripts

- `verify_kat7_tie.R`: Base-R verification check (`Rscript verify_kat7_tie.R`) confirming opposite-sign `KAT7` allocations fit all 20 observed short-read equivalence classes to `4.650e-10`.
- `validate_longread_groundtruth.py`: Recomputes the 4,554-call LRGASP calibration statistics directly from `summary_isoform_audit.csv`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/short-read-isoform-sign-reversals/
- **Lixiviant Workflows:**
  - `expression.isoform`: https://lixiviant.ai/docs/modules/expression/isoform/
- **Upstream Baseline Tools:** `Salmon` v1.10.1 frozen / v2.14.0 latest (`https://github.com/COMBINE-lab/salmon`), `tximport` v1.26.1 frozen / v1.42.0 latest (`https://bioconductor.org/packages/tximport`), `DESeq2` v1.38.3 frozen / v1.54.2 latest (`https://bioconductor.org/packages/DESeq2`), `fishpond` (`Swish`) v2.4.1 frozen / v2.20.0 latest (`https://bioconductor.org/packages/fishpond`), `minimap2` v2.24-r1122 (`https://github.com/lh3/minimap2`)
- **Primary Dataset & License:** Pardo-Palacios et al. (2024), ENCODE LRGASP `ENCSR588EJX`, `ENCSR266XAJ`, `ENCSR271KEJ`, `ENCSR127HKN` (`https://www.encodeproject.org/experiments/ENCSR588EJX/`, DOI `https://doi.org/10.1038/s41592-024-02298-3`, ENCODE External Data Use Policy `https://www.encodeproject.org/about/data-use-policy/`)
