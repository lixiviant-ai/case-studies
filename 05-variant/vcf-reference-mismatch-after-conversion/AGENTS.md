# AGENTS.md (`vcf-reference-mismatch-after-conversion`)

Operational instructions for coding agents and scientific automation working inside this companion directory for [Why does my VCF disagree with the reference?](https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/).

## Fast Offline Verification

Run all offline checks with Python 3.10+ standard library and `-B` (no bytecode clutter, zero network calls, zero Lixiviant credentials required):

```sh
python -B trace_snvs.py demo/before.tsv demo/after.tsv demo-check.tsv
python -B test_kit.py
python -B check_compact.py
python -B verify_vcf_reference_mismatch_after_conversion.py
```

`trace_snvs.py` exits with status 1 on `demo/before.tsv` versus `demo/after.tsv` (expected output `"missing=1  pos1=1"`), exits 0 on identical keyed SNV tuples, and exits 2 on invalid input or an existing output path. Always pass a fresh output filename and clean up temporary test outputs outside the repository.

## Full Pinned Rebuild, Two-Export Supplement, and Optional Linux Baseline

To reconstruct `reference.fa` (64,075,950 bytes, ~61.1 MiB), `source_ledger.tsv` (221 rows), all 9 sites-only `VCFv4.2` arms, and the `extra/` two-export split and `one_byte.vcf` controls from pinned Google DeepVariant/DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (`SOURCES.csv`, ~267 KiB downloads), write into temporary directories outside git tracking:

```sh
python -B build_study.py --fetch --cache /tmp/vcf_cache --out /tmp/vcf_work
python -B verify_build.py /tmp/vcf_work
python -B test_kit.py --work /tmp/vcf_work
python -B verify_vcf_reference_mismatch_after_conversion.py --work /tmp/vcf_work --cache /tmp/vcf_cache
python -B extra/check_exports.py /tmp/vcf_work /tmp/vcf_extra
```

On Linux or WSL with `bcftools 1.24`, `samtools 1.21`, `vcf_validator 0.11.0`, and `vcf_assembly_checker 0.11.0` on `PATH`, always build a separate fresh unindexed directory (`/tmp/vcf_work_tools`) reusing `/tmp/vcf_cache` before running `run_baselines.py` so manual `samtools faidx` indexing never conflicts with the fresh-index check:

```sh
python -B build_study.py --cache /tmp/vcf_cache --out /tmp/vcf_work_tools
python -B run_baselines.py /tmp/vcf_work_tools --ebi --out /tmp/vcf_baseline
python -B test_kit.py --work /tmp/vcf_work_tools --baseline /tmp/vcf_baseline
python -B extra/verify_extra.py /tmp/vcf_work /tmp/vcf_extra /tmp/vcf_extra_logs
```

## Public Lixiviant Workflows

All Lixiviant validation results in `results/variant_validate_summary.csv` and `results/one_byte_replay_controls.csv` came from local compiled runs (zero hosted quotes, jobs, or credit charges). No Lixiviant results are claimed for the two-export split cases in `extra/`. For hosted API or [`@lixiviant/mcp`](https://lixiviant.ai/docs/mcp/) runs on supported VCF 4.2/4.3 inputs, review the live decision contracts first:

- Primary workflow `variant.validate` (1 credit hosted): https://lixiviant.ai/docs/modules/variant/validate/
- Replay workflow `variant.verify` (2 credits hosted): https://lixiviant.ai/docs/modules/variant/verify/
- Follow-on allele normalization `variant.normalize`: https://lixiviant.ai/docs/modules/variant/normalize/
- Logical-role request template: `templates/lixiviant_request.json` and `quote.template.json` (not live quotes).

## Guardrails for Automated Agents

- Never recommend global `±1` shifts, blanket `chr` removal, automatic REF replacement, or `bcftools norm -c x` output for downstream analysis without reconciling excluded rows.
- Never claim `left_retained` (41/41 passing REF), `joined_retained` (125/125 passing REF, 19 misplaced, shared offset 0 only), or `mixed_selected` (186/186 passing REF, 77 moved) establishes an error-free conversion without joining submitted records by stable source key back to the upstream source.
- Report `alias_unmapped` (0/0 evaluable base comparisons, empty alias list) as unresolved and refused at file level, never as 0% or 100% agreement, and report failed local cross-file replays (`left_retained` vs. `original.vcf` and `one_byte.vcf` paired controls) strictly as `"cross-file replay failed"` without inferring internal detection mechanisms.
- Never commit raw downloads (`ref.fa.gz`, `ref.vcf.gz`, `reference.fa`, `*.vcf`), `__pycache__/`, or local paths into this companion folder.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/
- **Lixiviant Workflows:**
  - `variant.validate`: https://lixiviant.ai/docs/modules/variant/validate/
  - `variant.verify`: https://lixiviant.ai/docs/modules/variant/verify/
  - `variant.normalize`: https://lixiviant.ai/docs/modules/variant/normalize/
- **Upstream Baseline Tools:** `bcftools` 1.24 (https://github.com/samtools/bcftools/releases/tag/1.24), `samtools` 1.21 (https://github.com/samtools/samtools/releases/tag/1.21; manual https://www.htslib.org/doc/1.21/samtools-faidx.html), `EBIvariation` `vcf_validator` and `vcf_assembly_checker` v0.11.0 (https://github.com/EBIvariation/vcf-validator/releases/tag/v0.11.0)
- **Primary Upstream Repository & Pinned Inputs:** Google DeepVariant and DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (https://github.com/google/deepvariant/tree/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7, Poplin et al. 2018 DOI https://doi.org/10.1038/nbt.4235; repository code license BSD-3-Clause https://raw.githubusercontent.com/google/deepvariant/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7/LICENSE; raw test inputs remain at upstream URLs)
