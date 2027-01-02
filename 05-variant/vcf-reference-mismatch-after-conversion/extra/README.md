# What if only one of two exports moved?

This is a supplementary **local** experiment on the same chromosome 20 projection. It can be reproduced with Python. No Lixiviant results are claimed for the two-export split cases; the separate 4-cell local paired replay test on `one_byte.vcf` is recorded in `../results/one_byte_replay_controls.csv`. Use the companion's existing `build_study.py`, `trace_snvs.py`, and their normal input pins. The following commands assume a clean companion directory containing this `extra/` directory.

```sh
python -B build_study.py --fetch --cache cache --out work
python -B extra/check_exports.py work extra-output
```

Skip the first command if the verified `work/` already exists. The second requires a new destination. It checks the byte identities of the input VCF projection and decompressed FASTA. It writes three sites-only VCFs, paired keyed TSVs, and the four summary tables supplied here. Keep these inputs and outputs local. Follow the data provenance and reuse guidance for the original study.

## A two-export test

Split the 186 sorted substitutions using the **original one-based** position 10,050,000, approximately halfway through the region. Keep every position up to and including the split unchanged. In the second block, use each zero-based BED start as POS, shifting all 80 positions one base left. Keep every REF and ALT. The split rule uses no neighboring bases.

| Input | Correctly positioned | Moved | REF matches | Removed from the full file | Corrections shared by all rows |
| :--- | ---: | ---: | ---: | ---: | :--- |
| First export | 106 | 0 | 106/106 | Inapplicable | 0 |
| Second export | 0 | 80 | 19/80 | Inapplicable | +1 |
| Joined | 106 | 80 | 125/186 | 0 | None |
| Joined and filtered | 106 | 19 | 125/125 | 61 | 0 only |

We considered only -1, 0, and +1 as shared corrections. The joined file's first reference failure is at row 109, although row 107 is the first incorrect record. The first two altered rows, `src130` and `src131`, still match at their new positions. The useful workflow is to recover batch identities and compare each batch with its input. A global scan can miss a problem confined to one part.

Use this command to compare the source with the retained export.

```sh
python -B trace_snvs.py work/original.tsv extra-output/joined_retained.tsv joined-report.tsv
```

Expected status 1, with "missing=61  pos1=19  unchanged=106". Compare by the key from the original projection, never by newly assigned row numbers.

## What the sequence can tell you about the first error

Assume the exported rows remain in order. A prefix needs correction 0, then a suffix needs +1. Only these two corrections are candidates in this model. Allow a zero-length prefix or suffix. No missing-row identities, batch IDs, or source coordinates are used to infer the change point.

Let `k` be the number of rows in the observed file before the transition. Each row must match at its current position, one position right, or both. A row matching neither invalidates this model. The final row matching only at its current position gives a lower bound on `k`. The first row matching only after adding one gives an upper bound one less than its ordinal. With no such rows, use 0 and the observed file length as the default bounds. If the bounds cross, no such change point exists. Otherwise every integer between them fits, since the rows in between accept either choice.

| File being assessed | Possible prefix lengths among the submitted rows | Count |
| :--- | :--- | ---: |
| All 186 joined rows | 106, 107, or 108 | 3 |
| 125 survivors | 106 through 125, including an empty shifted suffix | 20 |

These intervals refer to their respective observed files. The second does not locate omitted rows in the original. The three original candidates imply checking `src130` and `src131` first. For this example, confirming that `src130` moved suffices to locate the boundary immediately before row 107 under the model.

For an optional methods note, an independent yes/no source check of row `i` tells us whether k >= i. With m candidates, a binary decision tree of depth h has at most 2^h leaves. Checking near the midpoint halves the candidates, reaching a worst-case bound of ceil(log2 m). Here that is two checks before filtering and five on the retained sequence. The script tests every candidate. This assumes the one-transition model, reliable independent checks, and free choice of a retained row. It does not authenticate arbitrary exports, establish source identity, or restore missing records. Skip the search when a complete source ledger is available.

## Sensitivity to the cut

The script also tests all 185 ways to divide these sorted rows into two nonempty blocks, always shifting only the second block left. Every filtered result contains at least one moved record and fits only zero as a global offset from the three considered. In 184 cases at least one record is removed. The last cut retains every record.

This is a property of two endpoints of this particular file. The first SNV, `src001`, remains unshifted and matches only offset 0. The last, `src221`, is always shifted and still matches at its new coordinate. The endpoints force the result for all such cuts. These are dependent rearrangements, not 185 independent replications. No general failure frequency follows.

## A separate one-byte control

`one_byte.vcf` changes only `src002` from 10,000,211 to 10,000,210. Both VCFs have 5,512 bytes. The script checks exactly one changed byte, complete record order, and 186 REF matches. The coordinate check still finds a movement.

```sh
python -B trace_snvs.py work/original.tsv extra-output/one_byte.tsv one-byte-report.tsv
```

Expect status 1 and "pos1=1  unchanged=185". A saved result paired with a different input is a separate test from a reference lookup. The executed 4-cell local paired replay test on `original.vcf` and `one_byte.vcf` is summarized in `../results/one_byte_replay_controls.csv`.

## Matched conventional tools

On Linux with samtools 1.21, bcftools 1.24, and the two EBIvariation 0.11.0 commands (`vcf_validator` and `vcf_assembly_checker`) on PATH, run the following from the companion root.

```sh
python -B extra/verify_extra.py work extra-output extra-logs
```

This creates a new log directory and a separate FASTA index, leaving `work/` intact. It checks all three candidate input hashes and source lookup results, bcftools mismatch diagnostics and first failure, EBI format checks, and the actual membership of EBI's retained file. Compare the resulting `matched_tools.tsv` with the supplied table. Expected nonzero statuses on the joined file are checked as part of the test. A changed version or diagnostic format needs review.

The output `row_offsets.tsv` checks the original uniform shifts as a separate calculation. Its first four numeric categories partition all 186 rows. The ALT and overlap columns are additional flags within mismatches. They must not be added to the partition totals.
