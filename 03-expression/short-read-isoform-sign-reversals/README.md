# Short-Read Isoform Sign Reversals — Companion Verification Package

**Benchmark:** ENCODE LRGASP Human Differentiation (`H1-hESC` vs. `H1-DE`, `n = 3` vs. `n = 3` split from identical RNA aliquots)  
**Reference:** Locked LRGASP GENCODE v38 + SIRVs (`lrgasp_gencode_v38_sirvs.gtf.gz`)  
**Live Lixiviant Workflow:** `expression.isoform` ([API documentation](https://lixiviant.ai/docs/modules/expression/isoform/))

## 10-Second Verification (Zero Lixiviant Required)

Verify directly in base R (zero external packages) on the `KAT7` (`ENST00000424009.6`) 20 × 16 short-read equivalence-class matrix that two non-negative isoform abundance allocations in normalized FPK units produce opposite fold-change directions while matching all 20 observed short-read equivalence-class count envelopes (max violation = 4.650e-10):

```bash
Rscript verify_kat7_tie.R
```

Recompute the transcriptome-wide calibration table directly from `summary_isoform_audit.csv`:

```bash
python3 validate_longread_groundtruth.py --audit-csv summary_isoform_audit.csv
```

## Key Measured Results

| Cohort (2,668 PacBio-evaluable confident `DESeq2` calls) | Evaluable Calls | PacBio Direction Match | PacBio Sign Reversals | Reversal Rate |
| :--- | ---: | ---: | ---: | ---: |
| Sign-resolved (74.7% of all 4,554 calls) | 2,227 | **98.65%** | 30 | **1.35%** |
| Sign-unresolved (25.3% of all 4,554 calls) | 441 | 96.60% | 15 | **3.40%** (2.52×, Fisher p = 0.0041) |
| Pure structural tie (zero-noise subset) | 18 | 88.89% | 2 | **11.11%** (8.25×, Fisher p = 0.0261) |
| Both `DESeq2` & `Swish` confident — Sign-resolved | 2,061 | **99.03%** | 20 | **0.97%** |
| Both `DESeq2` & `Swish` confident — Sign-unresolved | 266 | 98.12% | 5 | **1.88%** (1.94×, Fisher p = 0.149) |

- **`KAT7` (`ENST00000424009.6`, exon-6-skipped isoform, `chr17:+`):**
  - `Salmon + tximport + DESeq2`: log2FC = -1.02 (padj = 3.1 × 10⁻¹⁴), all 3 replicates down (20.8 → 11.7 TPM).
  - `Swish` (30 Salmon bootstraps, `nperms = 100`): log2FC = -1.02 (q = 7.5 × 10⁻⁷), also confident down.
  - Unique short-read equivalence classes: **0 of 14,952** compatible fragments across all 6 Illumina libraries.
  - Live Lixiviant `expression.isoform` (verified on the frozen 20 × 16 `KAT7` locus): **sign-unresolved (high-risk divergent or tie)**, admitting both downregulation (617.2 → 0.0 FPK) and upregulation (205.1 → 315.0 FPK, +0.62 log2FC short-read upper bound), while confirming canonical `ENST00000259021.9` as **sign-resolved down** (107.93–164.17 → 33.16–53.07 FPK) and sibling `ENST00000675278.1` as **sign-resolved up** (128.59–182.61 → 201.01–265.85 FPK). Under an equal-arm `KAT7` null control, live `expression.isoform` returns **0 of 16** confirmed directional calls and **0 of 16** high-risk flags.
  - Matched PacBio Sequel II full-length reads (same RNA aliquots, reference-only GENCODE v38): **log2FC = +0.82** (+0.88 exact full-splice-match across 14 → 42 exact 0-bp 13-intron molecules; 14 → 43 under ±3 bp tolerance in `summary_isoform_audit.csv`; SE ±0.44; 6.97 → 12.52 CPM), all 3 replicates up; isoform share triples from **6.3%** to **19.3%**, while total `KAT7` gene expression agrees across platforms (Illumina -0.68, PacBio -0.81).
- **Additional verified controls:** `TPM1` (`ENST00000403994.9`) reverses from -1.30 (`DESeq2`) / -1.23 (`Swish`) to +1.12 PacBio (isoform share 0.8% → 3.2%) and is flagged sign-unresolved, whereas sign-resolved `TPM1` siblings and cohort positive controls `PKM` (`ENST00000335181.10`, +2.32 Illumina vs. +2.21 PacBio) and `CYP26A1` (`ENST00000224356.5`, +7.68 Illumina vs. +7.13 PacBio) match direction across platforms.
- **Resolving assay guidance:** Across the 1,151 sign-unresolved calls in the frozen 2026-12-04 cohort audit, **217 calls** are resolvable via a targeted spanning splice-junction or exon assay (e.g., `GNAS` junction `chr20:58,889,046–58,895,612`), separated from multi-intron phasing loci like `KAT7`.

## Running Live `expression.isoform` on Your Own Salmon Cohort

Live `expression.isoform` ([docs](https://lixiviant.ai/docs/modules/expression/isoform/)) natively ingests unmodified Salmon `eq_classes.txt(.gz)` + `quant.sf(.gz)` + optional `gtf`, or a multi-replicate `salmon_cohort` `.tar`/`.tar.gz` archive paired with `metadata` TSV (up to 500,000 transcripts, 5,000,000 equivalence classes, and 128 cohort samples per run), returning deterministic bounds with zero sampling variance in `isoform_risk_report.tsv` and targeted coordinates in `validation_panel.bed`.

- Submit your `salmon_cohort` archive, sample metadata (see `sample_metadata_example.tsv`), optional `gtf`, and the options JSON in `lixiviant_request.json` to workflow `expression.isoform`.
- **Scope note:** Raw 50 GiB ENCODE FASTQs and full per-sample Salmon directories were not retained on disk after the 2026-12-04 benchmark run (`Salmon 1.10.1` with a transcriptome-only `k = 31` index without genome decoys). Accordingly, the 4,554-call transcriptome calibration and 217-call triage totals remain the frozen 2026-12-04 benchmark outputs, while live `expression.isoform` was verified directly on the frozen `KAT7` locus (16/16 transcript parity) and equal-arm null control.

## Files Included

- `verify_kat7_tie.R`: Standalone base-R check confirming both opposite-sign `KAT7` allocations fit all 20 short-read equivalence-class count envelopes.
- `validate_longread_groundtruth.py`: Reference-only PacBio validation and calibration script (runs offline against `summary_isoform_audit.csv`).
- `run_shortread_baseline.R`: Reproducible `tximport` + `DESeq2` (`txOut = TRUE`) + `Swish` (30 bootstraps, `nperms = 100`) baseline script.
- `summary_isoform_audit.csv`: Complete 4,554-row table covering every confident `DESeq2` multi-isoform human protein-coding call, short-read identifiability status, `Swish` bootstrap statistics, and matched PacBio ground truth.
- `lixiviant_request.json`: Live `expression.isoform` options JSON (`lixiviant.expression.isoform-salmon-whole.v1`) for running whole-transcriptome `salmon_cohort` audits.
- `sample_metadata_example.tsv`: Example 6-sample metadata table matching `H1_hESC` vs. `H1_DE` for the `metadata` input role.
- `results/calibration_summary_verified.csv`: Stratum-level PacBio reversal rates, 95% Wilson CIs, relative risks, and one-sided Fisher exact p-values.
- `results/kat7_wave2_locus_summary.csv`: Sanitized 16-isoform `KAT7` live `expression.isoform` bounds and sign-identifiability verdicts.
- `figures/short-read-isoform-sign-reversals-hero.png`: Publication dark-plate hero figure (`1600×900`).
- `figures/short-read-isoform-sign-reversals-calibration.png`: Publication dark-plate global calibration figure (`1600×900`).
- `DATA_PROVENANCE.md`: Complete ENCODE accessions, MD5/SHA-256 digests, software versions, and citations.
- `AGENTS.md` and `SKILL.md`: Agent operational guidance and reusable audit checklist for short-read isoform pipelines.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/short-read-isoform-sign-reversals/
- **Lixiviant Workflows:**
  - `expression.isoform`: https://lixiviant.ai/docs/modules/expression/isoform/
- **Upstream Baseline Tools:** `Salmon` v1.10.1 frozen / v2.14.0 latest (`https://github.com/COMBINE-lab/salmon`), `tximport` v1.26.1 frozen / v1.42.0 latest (`https://bioconductor.org/packages/tximport`), `DESeq2` v1.38.3 frozen / v1.54.2 latest (`https://bioconductor.org/packages/DESeq2`), `fishpond` (`Swish`) v2.4.1 frozen / v2.20.0 latest (`https://bioconductor.org/packages/fishpond`), `minimap2` v2.24-r1122 (`https://github.com/lh3/minimap2`)
- **Primary Dataset & License:** Pardo-Palacios et al. (2024), ENCODE LRGASP `ENCSR588EJX`, `ENCSR266XAJ`, `ENCSR271KEJ`, `ENCSR127HKN` (`https://www.encodeproject.org/experiments/ENCSR588EJX/`, DOI `https://doi.org/10.1038/s41592-024-02298-3`, ENCODE External Data Use Policy `https://www.encodeproject.org/about/data-use-policy/`)
