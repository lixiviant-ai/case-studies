# Why does my VCF disagree with the reference?

This companion repository reproduces every count, focal locus, two-export split, reversible BED conversion, and dark-plate figure in the canonical Lixiviant analysis at [Why does my VCF disagree with the reference?](https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/). Shifting 186 chromosome 20 biallelic SNVs one base left on a masked `hs37d5` test fixture triggers 145 reference mismatches and 41 accidental reference matches. Dropping those 145 mismatches leaves 41 passing records that sit at the wrong source positions while erasing the only rows that distinguished offset 0 from +1.

No raw publisher FASTA or VCF archive is redistributed here. Core verification, key tracing, the two-export supplement, and deterministic source reconstruction require only Python 3.10 or newer with zero Lixiviant account, API key, or paid job.

![Two panels on 186 chr20 biallelic SNVs shifted -1 on masked hs37d5. Left: src002 (C->T) in ACCAT (20:10,000,209-10,000,213) has adjacent Cs at 10,000,210 (shifted, ATCAT) and 10,000,211 (original, ACTAT); both pass REF. Right: 145/186 fail (78.0%) and 41 match (22.0%); survivors pass REF 41/41 (100%) but keep 0/41 original POS.](figures/vcf-reference-mismatch-hero.png)

## One-Minute Demo and Offline Verification

Run the key-comparison utility `trace_snvs.py` from the companion root on the two-row extract (`demo/before.tsv` and `demo/after.tsv`) using a fresh report filename:

```sh
python -B trace_snvs.py demo/before.tsv demo/after.tsv two-rows.tsv
```

The command intentionally exits with status 1 and prints `"missing=1  pos1=1"` to standard output. Opening `two-rows.tsv` shows `src001` (contig 20, position 10,000,117, C to T) absent after mismatch exclusion and `src002` (contig 20, position 10,000,211, C to T) surviving at position 10,000,210 (offset -1). Never reuse an existing output path; `trace_snvs.py` exits 2 rather than overwriting files.

Next, verify every shipped SHA-256 checksum, the 558 placements of 186 SNVs in `input/snv_windows.csv`, all 17 utility test cases, the 9-arm summary, the `extra/` two-export tables, and the 4-cell `one_byte.vcf` paired replay table offline:

```sh
python -B test_kit.py
python -B check_compact.py
python -B verify_vcf_reference_mismatch_after_conversion.py
```

All three offline commands exit with status 0 and require only Python 3.10+ standard library.

## Rebuild from Pinned Public Sources and Run Two-Export Supplement

To reconstruct the full 64,075,950-byte decompressed `reference.fa` (~61.1 MiB; 62,925,380 N bases plus one 100,140-bp A/C/G/T interval at 9,999,841 through 10,099,980 inclusive), all 221 source records, and all 9 sites-only VCF 4.2 arms from the pinned Google DeepVariant/DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (~267 KiB compressed downloads), allow roughly 250 MiB of disk space and run into a fresh `work` directory:

```sh
python -B build_study.py --fetch --cache cache --out work
python -B verify_build.py work
python -B test_kit.py --work work
python -B verify_vcf_reference_mismatch_after_conversion.py --work work --cache cache
python -B trace_snvs.py work/original.tsv work/restored.tsv restored-report.tsv
python -B extra/check_exports.py work extra-output
```

`build_study.py` checks compressed SHA-256 digests against `SOURCES.csv` before decompression (`ref.vcf.gz` and `ref.fa.gz`), verifies all 221 `PASS` records (186 selected biallelic SNVs, 34 biallelic non-SNVs, and 1 multiallelic row excluded by rule), and verifies that BED round-trip restoration (`POS = start0 + 1`) reproduces `original.vcf` byte for byte (`703032debd6b5ab52ffef46f71a14d13badb93aff7aa2e79d6b7158af6bb0ca9`). The `restored-report.tsv` comparison prints `"unchanged=186"` and exits 0.

`extra/check_exports.py` reproduces the supplementary two-export split at cutoff 10,050,000 (106 unchanged lower rows plus 80 left-shifted upper rows, where rows 107 `src130` and 108 `src131` match REF despite moving and the first mismatch appears at row 109 `src132`; filtering drops 61 failures and leaves 125/125 matching with 19 misplaced and shared offset 0 only), the exact per-row offset partition (`extra/row_offsets.tsv`), the 185-cut sensitivity scan (`extra/all_joins.tsv`), and the same-length 5,512-byte 1-byte substitution control `one_byte.vcf` (moving only `src002` from 10,000,211 to 10,000,210). See `extra/README.md` for full details.

## Optional Linux 4-Tool Baseline (Fresh Unindexed Build)

The shipped Linux reference tables (`expected/comparison.tsv`, `expected/versions.tsv`, and `extra/matched_tools.tsv`) record matched 4-tool Linux runs with [bcftools 1.24](https://github.com/samtools/bcftools/releases/tag/1.24), [samtools 1.21](https://github.com/samtools/samtools/releases/tag/1.21), and [EBIvariation 0.11.0](https://github.com/EBIvariation/vcf-validator/releases/tag/v0.11.0) (`vcf_validator` and `vcf_assembly_checker`). Both the earlier reference run and an independent fresh Linux prepublication review reproduced all 9 baseline rows, while our Windows Python 3.13.5 seek lookup matched all 8 evaluable arms plus the unresolved `alias_unmapped` control (0/0 evaluable base comparisons).

On Linux or WSL with all four commands on `PATH`, always build a separate unindexed directory (`work-tools`) reusing `cache/` so any earlier `samtools faidx work/reference.fa` index never conflicts with `run_baselines.py`:

```sh
python -B build_study.py --cache cache --out work-tools
python -B run_baselines.py work-tools --ebi --out baseline
python -B test_kit.py --work work-tools --baseline baseline
python -B extra/verify_extra.py work extra-output extra-logs
```

To run `bcftools` and `samtools` without the two EBIvariation binaries, omit `--ebi` and omit `--baseline` (unrun EBI cells appear as `not_run` in `baseline/comparison.tsv`).

## Scope of Local Lixiviant Runs

The summary tables `results/variant_validate_summary.csv` and `results/one_byte_replay_controls.csv` pair the local Python and Linux reference baselines with direct local runs of Lixiviant [`variant.validate`](https://lixiviant.ai/docs/modules/variant/validate/) (v1, 1 credit on the hosted API) and [`variant.verify`](https://lixiviant.ai/docs/modules/variant/verify/) (v1, 2 credits on the hosted API) executed on a compiled local build with zero hosted API quotes, jobs, or credit charges.

- Seven byte-distinct files underpin the 9 baseline labels: `original`, `restored`, and `alias_mapped` share identical input bytes (`703032de...`) and reuse the accepted validation (186 alleles) and valid self-replay of `original`.
- `left`, `right`, and `alias_unmapped` (`aliases: []`, empty alias list) received fail-closed file-level refusals from `variant.validate` with no per-row mismatch count emitted. Per-row mismatch counts (145 left, 143 right) come from the independent lookup, `bcftools norm -c w`, and `vcf_assembly_checker`.
- `left_retained` (41 rows), `right_retained` (43 rows), and `mixed_selected` (186 rows, 77 moved by reference-guided selection) passed `variant.validate` and self-replay in `variant.verify`, while cross-file replay of the `left_retained` archive against `original.vcf` failed. Joining `record_lineage.jsonl.gz` submitted row ordinals through VCF `ID` back to `source_ledger.tsv` exposes every moved and omitted upstream site (`src002` is submitted row 1 of `left_retained` and source row 2 of `original`).
- In the separate 4-cell paired local control (`results/one_byte_replay_controls.csv`), `one_byte.vcf` (5,512 bytes, 186 rows, 1 differing byte moving `src002` from 10,000,211 to 10,000,210, 186/186 REF matches) passed local `variant.validate` and self-replay, while both reciprocal cross-file replays (`original` archive vs. `one_byte.vcf` and `one_byte` archive vs. `original.vcf`) failed. Those outcomes are restricted to the tested local pairs without inferring internal detection mechanisms. No Lixiviant results are claimed for the two-export split cases in `extra/`.

Validation and replay establish consistency with the supplied VCF and reference only. Neither judges biological call accuracy nor detects an upstream shift from a filtered VCF alone without the upstream source key.

## Repository Layout

| Path | Role |
| :--- | :--- |
| `trace_snvs.py` | Zero-dependency key-comparison utility for one-to-one same-assembly SNV TSV exports |
| `check_compact.py` | Compact offline script reproducing 558 placements and ordered neighbor counts from `input/snv_windows.csv` |
| `verify_vcf_reference_mismatch_after_conversion.py` | Consolidated standalone zero-Lixiviant verifier (offline by default; full FASTA and VCF checks with `--work`) |
| `build_study.py`, `verify_build.py` | Pinned source downloader, SHA-256 verifier, 9-arm sites-only VCF 4.2 builder, and seek-based FASTA verifier |
| `run_baselines.py`, `test_kit.py` | Optional Linux 4-tool baseline runner and offline/rebuilt/baseline test suite |
| `extra/` | Supplementary two-export split (`check_exports.py`), Linux tool check (`verify_extra.py`), `one_byte.vcf` builder, 5 TSV tables, and `extra/README.md` |
| `demo/before.tsv`, `demo/after.tsv` | Two-row quickstart extract (`src001`, `src002`) |
| `input/snv_windows.csv` | 186 three-base SNV windows (SHA-256 verified) |
| `expected/` | Reference 4-tool comparison (`comparison.tsv`, `versions.tsv`), ledgers, derived hashes, and candidate request JSON |
| `results/` | Published 9-arm comparison (`variant_validate_summary.csv`), 4-cell `one_byte` paired replay (`one_byte_replay_controls.csv`), 4 focal 5-mers (`focal_windows.csv`), and mismatch ambiguity counts (`mismatch_ambiguity.csv`) |
| `templates/`, `quote.template.json`, `Reader_Report.md` | Conversion review form, reconciliation headers, and logical-role API request template (not live quotes or receipts) |
| `figures/`, `render_figures.py` | Dark-plate PNG/SVG figures, `lixfig.py`, captions, alt-text, and deterministic plotting script |
| `SOURCES.csv`, `DATA_PROVENANCE.md`, `SHA256SUMS.txt`, `sha256_manifest.json` | Upstream pins, programmatic row counts, provenance, and file integrity manifests |

## Re-rendering Figures

Core checks need no third-party packages. To regenerate both dark-plate figures from `results/` and `expected/summary.tsv`, install `matplotlib==3.10.8`, point `LIXIVIANT_FONT_DIR` to a local folder containing static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run `python -B render_figures.py`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/
- **Lixiviant Workflows:**
  - `variant.validate`: https://lixiviant.ai/docs/modules/variant/validate/
  - `variant.verify`: https://lixiviant.ai/docs/modules/variant/verify/
  - `variant.normalize`: https://lixiviant.ai/docs/modules/variant/normalize/
- **Lixiviant Guides & Related Analyses:**
  - MCP Server (`@lixiviant/mcp`): https://lixiviant.ai/docs/mcp/
  - Quotes API Guide: https://lixiviant.ai/docs/quotes/
  - MC38 Tumor Origins: https://lixiviant.ai/analyses/mc38-tumor-origins/
  - HG002 Callset Equivalence and Phasing: https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/
- **Upstream Baseline Tools:** `bcftools` 1.24 (https://github.com/samtools/bcftools/releases/tag/1.24), `samtools` 1.21 (https://github.com/samtools/samtools/releases/tag/1.21; manual https://www.htslib.org/doc/1.21/samtools-faidx.html), `EBIvariation` `vcf_validator` and `vcf_assembly_checker` v0.11.0 (https://github.com/EBIvariation/vcf-validator/releases/tag/v0.11.0)
- **Primary Upstream Repository & Pinned Inputs:** Google DeepVariant and DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (https://github.com/google/deepvariant/tree/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7, Poplin et al. 2018 DOI https://doi.org/10.1038/nbt.4235; repository code license BSD-3-Clause https://raw.githubusercontent.com/google/deepvariant/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7/LICENSE; raw test inputs remain at upstream URLs)
