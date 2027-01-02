# Data Provenance (`vcf-reference-mismatch-after-conversion`)

This document records the upstream test fixtures, repository licensing scope, programmatic row counts for every shipped table, and execution boundaries behind the analysis [Why does my VCF disagree with the reference?](https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/).

## Primary Upstream Fixture and Attribution

Both raw inputs are fetched on demand from the Google DeepVariant and DeepTrio GitHub repository at pinned commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7`. The repository carries a top-level `BSD-3-Clause` code license (`Copyright 2020 Google LLC.`), while external test data files remain upstream rather than redistributed here; `build_study.py --fetch` downloads both compressed files (~267 KiB total) from `SOURCES.csv` and verifies their exact SHA-256 digests before decompression.

| Local Cache Name | Upstream Path (Commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7`) | Bytes | SHA-256 |
| :--- | :--- | ---: | :--- |
| `ref.vcf.gz` | `deepvariant/testdata/input/test_nist.b37_chr20_100kbp_at_10mb.vcf.gz` | 5,728 | `50cf21fa136216c6aa92d71120d275965cbc0507d82ec1e98800713d92ef3044` |
| `ref.fa.gz` | `deeptrio/testdata/input/hs37d5.chr20.fa.gz` | 267,972 | `e865f8bebc13539fbad97fc4cb2b2dd7af08da2bceab7773dd44a52fe8448494` |

Decompressing `ref.fa.gz` produces `reference.fa` (64,075,950 bytes, ~61.1 MiB, SHA-256 `6abfba8b7d2176a6ea3d7d1a05d3d125a1940d492d7ec4c0eba4c71f1b29dde1`), a single-contig masked test fixture named 20 (length 63,025,520 bp, unwrapped uppercase sequence SHA-256 `c749110f05671dca127923836e26d15cb7041090a1d6554865573b14c1d3b552`). Exactly 62,925,380 positions are unknown `N` bases, leaving one contiguous 100,140-bp `A/C/G/T` window spanning positions 9,999,841 through 10,099,980 inclusive. This fixture is not whole-chromosome GRCh37 or `hs37d5`, and pairing VCF contig `chr20` with FASTA contig 20 is a fixture-specific convention supported locally by all 221 source REF spans rather than a general renaming rule.

## Derived Projections and Scope Partition

The upstream `VCFv4.1` file (`human_g1k_v37.fasta`, contig `chr20`) contains 221 `PASS` records. `build_study.py` numbers them `src001` through `src221` and partitions them strictly by allele structure before any reference trial: 186 unambiguous biallelic SNVs selected for the comparison, 34 biallelic non-SNVs excluded by rule, and 1 multiallelic record excluded by rule. No record is dropped for failing a reference check during dataset construction.

Seven byte-distinct sites-only `VCFv4.2` files (`QUAL`, `FILTER`, and `INFO` set to `.`; zero samples or genotypes) underpin the 9 baseline labels, because `original`, `restored`, and `alias_mapped` share identical bytes (`703032debd6b5ab52ffef46f71a14d13badb93aff7aa2e79d6b7158af6bb0ca9`). The `original`, `left`, and `right` arms represent 558 placements of the same 186 SNVs, not 558 independent variants. The supplementary `extra/` scripts add three additional constructed VCFs on the same projection: `joined.vcf` (106 unchanged rows plus 80 left-shifted rows at cutoff 10,050,000), `joined_retained.vcf` (125 passing rows), and `one_byte.vcf` (5,512 bytes, 1 differing byte moving `src002` from 10,000,211 to 10,000,210). All shifts, split examples, and reference-guided controls are constructed demonstrations, not estimates of real-world error rates, DeepVariant defects, or clinical risk.

## Shipped Tabular Files (Programmatic Row Counts)

Every shipped CSV and TSV file below was counted programmatically (excluding header lines) via Python `csv.reader`. Checksums for all companion files appear in `SHA256SUMS.txt` and `sha256_manifest.json`.

| Relative Path | Data Rows | Columns | Contents |
| :--- | ---: | ---: | :--- |
| `SOURCES.csv` | 2 | 3 | Pinned raw GitHub URLs and compressed SHA-256 digests |
| `demo/before.tsv` | 2 | 5 | Two-row quickstart source extract (`src001`, `src002`) |
| `demo/after.tsv` | 1 | 5 | Retained shifted row (`src002` at 10,000,210) for quickstart demo |
| `input/snv_windows.csv` | 186 | 6 | Three-base FASTA windows around the 186 selected biallelic SNVs |
| `expected/position_ledger.csv` | 558 | 7 | All 558 placements (offsets 0, -1, +1) across the 186 SNVs |
| `expected/reference.csv` | 3 | 5 | Per-offset totals for offsets 0, -1, and +1 |
| `expected/summary.tsv` | 8 | 8 | Evaluable 8-arm match, mismatch, movement, missing, tie, and ALT-match counts |
| `expected/comparison.tsv` | 9 | 8 | Pinned Linux 4-tool baseline exits and match counts across all 9 arms |
| `expected/versions.tsv` | 4 | 2 | Pinned Linux baseline tool versions (`bcftools`, `samtools`, `vcf_validator`, `vcf_assembly_checker`) |
| `extra/all_joins.tsv` | 185 | 8 | Sensitivity table across all 185 internal split points on the sorted 186-SNV projection |
| `extra/boundaries.tsv` | 2 | 9 | One-transition prefix bounds and worst-case binary probe counts before and after filtering |
| `extra/case_summary.tsv` | 3 | 9 | Match, movement, global offset, byte size, and SHA-256 summary for `joined`, `joined_retained`, and `one_byte` |
| `extra/matched_tools.tsv` | 3 | 8 | Fresh Linux 4-tool baseline exits and match counts for `joined`, `joined_retained`, and `one_byte` |
| `extra/row_offsets.tsv` | 2 | 7 | Exact per-row 4-way offset partitions (118/27/28/13 left, 115/28/29/14 right) plus mismatch ALT/overlap flags |
| `results/variant_validate_summary.csv` | 9 | 16 | Unified 9-arm summary joining local lookup, Linux reference baseline, and local Lixiviant runs |
| `results/one_byte_replay_controls.csv` | 4 | 13 | Executed 4-cell local paired replay controls on `original.vcf` and `one_byte.vcf` (zero hosted jobs) |
| `results/focal_windows.csv` | 4 | 13 | Five-base local FASTA windows and shift outcomes for `src001`, `src002`, `src003`, and `src015` |
| `results/mismatch_ambiguity.csv` | 2 | 8 | Non-disjoint tied-neighbor and FASTA-equals-ALT mismatch counts with exact overlaps (`left`, `right`) |
| `templates/claims.tsv` | 0 | 11 | Blank claim-register header template for user audits |
| `templates/comparison_summary.csv` | 0 | 5 | Blank comparison header template |
| `templates/reconciliation.tsv` | 0 | 18 | Blank multi-stage conversion reconciliation header template |
| `templates/service_observations.tsv` | 0 | 18 | Blank observation log header template |

## Execution Boundaries and Reference Baselines

- **Independent Python Verification:** Executed freshly on Windows Python 3.13.5 from pinned downloads via `build_study.py --fetch`, `verify_build.py`, `test_kit.py --work`, `extra/check_exports.py`, and `verify_vcf_reference_mismatch_after_conversion.py`. All 24 derived baseline hashes, 4 rebuilt `extra/` TSVs, 558 placements, shared-offset sets, BED round-trips, and 17 `trace_snvs.py` tests passed.
- **Linux 4-Tool Reference Comparison:** Columns for `bcftools 1.24` (HTSlib 1.24, source tarball SHA-256 `8caddc22610ee2851666047c859bb91da0c1e32d0c2ec553db6f153ad130e46f`), `samtools 1.21` (HTSlib 1.21), and `EBIvariation 0.11.0` (`vcf_validator` SHA-256 `b365ca6c1d9dc32e0688167b37c8ab4d717fc3944cf35e3b6888220be3d5fc9e`, `vcf_assembly_checker` SHA-256 `8531809e1de476afe0bd3be4b1873fce3df49472cdab143106b7f3282b1a8cb0`) in `expected/comparison.tsv`, `expected/versions.tsv`, and `extra/matched_tools.tsv` were verified on Linux (both in the initial Linux reference run and in an independent fresh Linux prepublication review) rather than re-executed on Windows. They agree with the independent Python lookup on all evaluable cases plus the unresolved `alias_unmapped` control (0/0 evaluable base comparisons). Always run `run_baselines.py` against a separate unindexed `work-tools` build reusing `cache/` so an existing `.fai` from manual `samtools faidx` inspection does not trigger the fresh-index safeguard. Upstream `bcftools` and `samtools` 1.25 are newer releases; exact SNV REF lookups on plain VCFs are deterministic across minor releases.
- **Local Lixiviant Runs:** Outcomes in `results/variant_validate_summary.csv` and `results/one_byte_replay_controls.csv` reflect local runs of [`variant.validate`](https://lixiviant.ai/docs/modules/variant/validate/) (v1, 1 credit hosted) and [`variant.verify`](https://lixiviant.ai/docs/modules/variant/verify/) (v1, 2 credits hosted) executed on a compiled local build using the exact candidate request `expected/request.candidate.json` (`fail_closed`, profile `s2-deepvariant-masked-20-v1`, empty alias list `aliases: []`). Across the 7 byte-distinct baseline arms, 4 accepted arms passed matching self-replay, 3 shifted/unmapped arms were refused at file level, and cross-file replay of the `left_retained` archive against `original.vcf` failed. In the separate 4-cell paired control on `original.vcf` and `one_byte.vcf`, both self-replays succeeded and both cross-file replays failed. Zero hosted API quotes, jobs, or charges were run, and no Lixiviant results are claimed for the two-export split cases.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/vcf-reference-mismatch-after-conversion/
- **Lixiviant Workflows:**
  - `variant.validate`: https://lixiviant.ai/docs/modules/variant/validate/
  - `variant.verify`: https://lixiviant.ai/docs/modules/variant/verify/
  - `variant.normalize`: https://lixiviant.ai/docs/modules/variant/normalize/
- **Upstream Baseline Tools:** `bcftools` 1.24 (https://github.com/samtools/bcftools/releases/tag/1.24; Danecek et al. 2021 DOI https://doi.org/10.1093/gigascience/giab008), `samtools` 1.21 (https://github.com/samtools/samtools/releases/tag/1.21; manual https://www.htslib.org/doc/1.21/samtools-faidx.html), `EBIvariation` `vcf_validator` and `vcf_assembly_checker` v0.11.0 (https://github.com/EBIvariation/vcf-validator/releases/tag/v0.11.0), `vt normalize` method (Tan, Abecasis & Kang 2015 DOI https://doi.org/10.1093/bioinformatics/btv112)
- **Primary Upstream Repository & Pinned Inputs:** Google DeepVariant and DeepTrio commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` (https://github.com/google/deepvariant/tree/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7, Poplin et al. 2018 DOI https://doi.org/10.1038/nbt.4235; repository code license BSD-3-Clause https://raw.githubusercontent.com/google/deepvariant/be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7/LICENSE; raw test inputs remain at upstream URLs)
