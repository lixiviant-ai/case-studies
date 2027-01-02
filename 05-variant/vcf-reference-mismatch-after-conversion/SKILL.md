---
name: vcf-reference-mismatch-after-conversion
description: Diagnose VCF reference allele mismatches after BED export, contig renaming, or assembly conversion, reconcile surviving variants by stable source key, and verify VCF-to-FASTA consistency.
---

# VCF Reference Mismatch Triage and Source Reconciliation

Use this workflow when a VCF triggers `Reference allele mismatch`, missing-contig errors, or clean post-filtering validation after BED conversion, dataframe export, combined multi-batch exports, contig renaming, or liftover. Full scientific context lives in [Why does my VCF disagree with the reference?](https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/).

## Step 1: Preserve Originals and Inspect Reference Identity

1. Keep the upstream source VCF, intermediate conversion tables, and target FASTA read-only; work exclusively on copies in a fresh directory.
2. Check FASTA sequence identifiers for duplicates, build a fresh `.fai` index with `samtools faidx work/reference.fa`, and compare contig names, lengths, assembly accessions, soft masking versus unknown `N` bases, and digests against the caller bundle.
3. Inspect one failing locus and one passing neighbor in a 5-base FASTA slice (for example, `samtools faidx work/reference.fa 20:10000209-10000213` returns `ACCAT`, showing adjacent C bases where both 10,000,210 and 10,000,211 pass literal REF lookup for `src002`). If exports were combined, check each import separately and inspect passing rows immediately before the first mismatch (`src130` and `src131` moved before the first failure at `src132` in `extra/check_exports.py`).

## Step 2: Reconcile Source Keys Before Trusting Passing Survivors

1. For one-to-one same-assembly SNV exports, prepare five-column TSVs (`key`, `contig`, `pos1`, `ref`, `alt`) carrying an immutable upstream source key independent of `POS` and row order.
2. Run `python -B trace_snvs.py before.tsv after.tsv report.tsv` using a fresh report filename on every run (exit 0 indicates tuple equality, exit 1 flags missing, unexpected, or moved rows, exit 2 flags invalid input or an existing report path).
3. For BED exports, enforce zero-based half-open `[p-1, p)` to one-based `POS = start0 + 1` (or `[p-1, p-1+L)` for literal REF spans of length `L`, which can differ from affected intervals due to padding), regenerate the entire VCF from complete upstream intervals and an allele sidecar, and confirm exact hash and key-trace recovery (`"unchanged=186"` on the companion fixture).
4. For indels, multiallelic splits, or genuine assembly liftover, use `templates/reconciliation.tsv` and `Reader_Report.md` rather than position-only SNV tracing. Never auto-repair mismatches to the nearest matching base (27/145 left and 28/143 right mismatches have tied flanking matches) or assume `FASTA == ALT` indicates a swap (35/145 left and 52/143 right occurred with zero swaps; 7 left and 11 right overlap).

## Step 3: Validate Supported VCF Inputs and Replay Saved Bundles

1. Run `bcftools norm -f work/reference.fa -c e` for strict fail-fast gating, `bcftools norm -f work/reference.fa -c w` for per-record `REF_MISMATCH` diagnostics, and `vcf_validator` plus `vcf_assembly_checker` (`EBIvariation v0.11.0`) for format and base checks. Keep `run_baselines.py` pointed at a separate fresh unindexed `work-tools` build reusing `cache/`. Never accept `bcftools norm -c x` output without reconciling excluded rows and surviving keys.
2. When a reproducible audit bundle bound to input digests and submitted allele lineage is needed, inspect [`variant.validate`](https://lixiviant.ai/docs/modules/variant/validate/) (1 credit hosted) via the REST API or [`@lixiviant/mcp`](https://lixiviant.ai/docs/mcp/) using `templates/lixiviant_request.json` and `quote.template.json` as logical-role starting points.
3. Replay saved `result.lvb` archives against their inputs using [`variant.verify`](https://lixiviant.ai/docs/modules/variant/verify/) (2 credits hosted), and join `record_lineage.jsonl.gz` submitted row ordinals through VCF `ID` back to your upstream source key before signing off. Proceed to [`variant.normalize`](https://lixiviant.ai/docs/modules/variant/normalize/) only after reference consistency and upstream provenance are settled.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/
- **Lixiviant Workflows:**
  - `variant.validate`: https://lixiviant.ai/docs/modules/variant/validate/
  - `variant.verify`: https://lixiviant.ai/docs/modules/variant/verify/
  - `variant.normalize`: https://lixiviant.ai/docs/modules/variant/normalize/
- **Upstream Baseline Tools:** `bcftools` 1.24 (https://github.com/samtools/bcftools/releases/tag/1.24), `samtools` 1.21 (https://github.com/samtools/samtools/releases/tag/1.21; manual https://www.htslib.org/doc/1.21/samtools-faidx.html), `EBIvariation` `vcf_validator` and `vcf_assembly_checker` v0.11.0 (https://github.com/EBIvariation/vcf-validator/releases/tag/v0.11.0)
- **Primary Upstream Repository & Pinned Inputs:** Google DeepVariant and DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (https://github.com/google/deepvariant/tree/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7, Poplin et al. 2018 DOI https://doi.org/10.1038/nbt.4235; repository code license BSD-3-Clause https://raw.githubusercontent.com/google/deepvariant/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7/LICENSE; raw test inputs remain at upstream URLs)
