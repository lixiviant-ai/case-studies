# If a TMT reference channel fails, which comparisons can we keep?

Companion to the [Lixiviant TMT reference-channel case study](https://lixiviant.ai/analyses/tmt-reference-channel-failure/). We simulated single-reference omissions across ten proteins from the pinned MSstatsTMT 2.22.0 teaching subset. A separate hypothetical planning exercise compares how many reference positions to reserve when a physical channel goes missing or its identity is uncertain.

**The practical decision.** Identify which physical reference contributes to each comparison. When independent QC identifies a faulty channel, remove it across every repeat injection of its mixture and recheck what remains. When the culprit is unknown, keep both explanations open; if the permitted ranges disagree on direction, report the ambiguity.

![Simulated omissions in ten proteins. Of 100 comparisons, 79, 36, 11 and 0 moved by more than 0.025, 0.05, 0.10 and 0.20 log2. The unadjusted ranges use ±0.03 per sound reference. With one possible bad copy, Q9UGP8's estimate lies between two ranges, Q9Y450 has no compatible range and P04406 stays positive. Allowing two errors gives Q9Y450 three ranges.](figures/tmt-reference-audit-hero.png)

## Data and calculation

We used [MSstatsTMT 2.22.0](https://github.com/bioc/MSstatsTMT/tree/f19cc088e979b3b8d4b657de60778f9266055466), commit `f19cc088e979b3b8d4b657de60778f9266055466`. The pinned object [data/input.pd.rda](https://github.com/bioc/MSstatsTMT/blob/f19cc088e979b3b8d4b657de60778f9266055466/data/input.pd.rda) has SHA-256 `3803ec126bb93dc050c81991862817f4de11fec5bb1d5f80c907169367b51e16`. Although `man/input.pd.Rd` lists 20,110 rows, the shipped binary holds 20,360 rows with 180 missing or non-positive intensities (40 in references).

1. Retain 1,968 of 2,036 ten-channel feature groups with positive finite measurements in all ten channels across 15 runs; freeze this set before any simulated omission.
2. Within each protein and technical run, sum retained linear intensities per reporter channel, divide the mean of the two nominal 0.5 sample channels by the active reference mean (126 and 131 intact, or the surviving copy), take log2, and average three runs per mixture.
3. Subtract the higher-numbered mixture from the lower-numbered mixture (M1 minus M2 through M4 minus M5). Ten teaching proteins and ten mixture pairs give 100 overlapping comparisons.
4. Omit each of ten physical references separately across all three technical runs of its mixture. Four hundred endpoint omissions can move the comparison; all 600 non-endpoint omissions leave it unchanged (0.0 shift).
5. Measure the largest absolute change from the intact two-reference estimate and count a strict sign reversal whenever an omission moves a positive estimate below zero or a negative estimate above zero.

| Movement above (log2) | Comparisons affected at least once (out of 100) | Omission tests above the limit (out of 400) |
| ---: | ---: | ---: |
| 0.025 | 79 | 216 |
| 0.050 | 36 | 92 |
| 0.100 | 11 | 20 |
| 0.200 | 0 | 0 |

Twenty of the 400 omission tests moved a comparison by more than 0.10 log2, affecting 11 of the 100 comparisons. All 20 movements above 0.10 log2 traced to Q9UGP8 in mixture 1 (four pairs) and Q9Y450 in mixtures 2 and 3 (seven distinct pairs). Of 42 comparisons with any sign reversal, only one started beyond ±0.10 out of 29 starting outside ±0.10. Requiring at least two complete feature groups per run left 6 of 93 above 0.10; requiring at least five retained 76 pairs and excluded all 11 previously flagged without resolving them.

The matched internal reference scaling check adapts Plubell et al. (2017): under matched preprocessing, subtracting two log2 mixture summaries algebraically cancels the common 15-run geometric target (max absolute difference 6.20e-15). Equalizing channel totals across the ten proteins within each run retained the same 11 of 100 comparisons above 0.10 (16 of 400 omission tests; 46 of 100 comparisons changed sign at least once) and raised ±0.03 duplicate reference gaps from 23 of 50 to 24 of 50. We did not run native MSstatsTMT differential-abundance modeling.

## What the local checks show

Assume each sound three-run log2 reference summary stays within ±0.03 log2 of its pool level in that plex, with sample measurements fixed. Here k is the maximum number of unidentified unreliable physical references among the four contributing copies in one individual comparison. The rounded ranges below summarize offline local checks of `proteomics.plex-reference-audit.v1` (`tables/audit_workflow_verification.csv`, 19 rows).

| Comparison and scale | k | Compatible log2 differences | Interpretation |
| :--- | ---: | :--- | :--- |
| Q9UGP8 M1 − M4 (unadjusted) | 1 | [−0.069, +0.036] and [+0.165, +0.271] | Zero lies in the first range; intact +0.094 and descriptive midpoint +0.101 fall in the gap |
| Q9Y450 M2 − M3 (unadjusted) | 1 | None | Both mixtures have incompatible duplicate readings under ±0.03 (empty; no midpoint or width) |
| Q9Y450 M2 − M3 (unadjusted) | 2 | [−0.167, −0.047], [+0.050, +0.174], and [+0.270, +0.390] | Both signs remain possible while zero is excluded (narrow ±0.12, k = 0 assumes neither copy is bad) |
| P04406 M1 − M3 (unadjusted) | 0 | [+0.082, +0.161] | All contributing runs have at least 28 complete feature groups |
| P04406 M1 − M3 (unadjusted) | 1 | [+0.058, +0.185] | Positive on the unadjusted scale; its 0.127 span exceeds a 0.12 precision target |
| P04406 M1 − M3 (run-level totals equalized) | 1 | [−0.035, +0.097] | Estimate drops from +0.122 to +0.031; both adjusted ranges (k = 0: [−0.021, +0.083]; k = 1: [−0.035, +0.097]) include zero |

At ±0.03, two sound readings in one plex can differ by at most 0.06 log2. Of 50 protein-mixture groups, 23 exceeded 0.06 before sample-loading adjustment and 24 exceeded it afterward. Establish credible bounds from independent QC on your reporting scale; this exercise diagnoses no physical failure, estimates no lab failure rate, and makes no biological or statistical inference.

## Hypothetical TMT10 planning exercise

![Five hypothetical TMT10 plexes have 45 non-reference positions initially. Protecting A-B alone versus all pairs leaves 43 versus 40 after allowing one identified loss, or 41 versus 35 for one unidentified error. With one spare per plex, identified-loss protection costs 3 units at a 0.12 log2 span and 9 at 0.08. A separate six-unit plan for an unidentified error needs four spares. Prices and bounds are illustrative.](figures/tmt-reference-design-square.png)

Assume five TMT10 plexes share one sound pool, every plex needs at least one reference, plex offsets are independent, no other links exist, sound references stay within ±0.03 log2, and the target span is 0.12 log2. The failure allowance covers one physical copy across the design; a common-cause preparation error hitting multiple copies of one faulty pool falls outside this model.

| Protection across five plexes | Reference positions | Non-reference positions | Plexes for 43 non-ref positions | Total refs at expanded capacity |
| :--- | ---: | ---: | ---: | ---: |
| Baseline (no failures) | 5 | 45 | 5 | 5 |
| Identified loss for A–B only | 7 | 43 | 5 | 7 |
| Identified loss for all 10 pairs | 10 | 40 | 6 | 12 |
| Unidentified error for A–B only | 9 | 41 | 6 | 10 |
| Unidentified error for all 10 pairs | 15 | 35 | 7 | 21 |

Protecting A–B only leaves the other nine original pairs without the stated guarantee. Expanding capacity to fit 43 non-reference positions requires extra references in each added plex as well (7, 12, 10, and 21 total references across the four non-baseline rows).

On the separate **one-spare menu**, A and B each start with one baseline ±0.03 reference (0 added units) and have room for at most one spare each (Standard ±0.03 costs 1 in A or 2 in B; Tighter ±0.01 costs 4 in A or 5 in B). For span limits 0.12, 0.08, 0.06, and 0.04 log2, minimum added prices with no loss are 0, 4, 9, and 9 units; under one identified loss they are 3 units, 9 units, and no eligible one-spare layout at 0.06 or 0.04.

With one unidentified error, no layout allowing at most one spare per plex can guarantee a finite worst-case span (even though observed readings can still give a finite range, as in Q9UGP8). A separate **plan with four standard spares** adds two in A and two in B (6 illustrative units) and meets 0.12 log2; with up to two standard spares per plex and no tighter options, neither 0.08 nor 0.06 is achievable. All prices are invented units with no facility quotes or external API runs.

## Checking the companion

Run from this directory using Python 3.10+ (standard library only; zero credentials or network needed for manifest and arithmetic verification). A figure-manifest check validates saved records; regenerating artwork is documented separately in [figures/README.md](figures/README.md).

```sh
python -B verify_companion.py
python -B design.py
```

We do not redistribute the third-party teaching binary. The first fetch requires network access and checks SHA-256 before decoding; once cached at `local/input.pd.rda`, run `python -B pilot.py` locally.

```sh
python -B pilot.py --fetch
python -B verify_companion.py
python -B irs_baseline_check.py --source local/input.pd.rda --compare
```

For the optional NumPy/pandas cross-check, install packages from `requirements.txt` inside an isolated environment and run:

```sh
python -m pip install -r requirements.txt
python -B crosscheck.py --results replayed
```

| Files | Purpose |
| :--- | :--- |
| `results/flow.csv`, `channel_map.csv`, `run_summary.csv`, `plex_summary.csv` | Source counts, reporter roles, feature-group support, and mixture aggregation |
| `results/known_deletions.csv`, `protein_pairs.csv`, `sensitivity.csv`, `agreement_screen.csv`, `disagreement.csv` | Individual omissions, pair counts, duplicate reference gaps, and two-plex teaching example |
| `results/capacity.csv`, `illustrative_layouts.csv`, `price_menu.csv`, `price_frontier.csv` | Hypothetical five-plex allocations and the one-spare price menu |
| `tables/irs_comparison.csv`, `irs_ref_gap_comparison.csv`, `irs_summary.json` | Matched internal reference scaling and run-level sample-loading sensitivity |
| `tables/audit_workflow_verification.csv`, `tables/design_workflow_verification.csv` | Saved summaries of offline local workflow checks (19 audit rows, 23 design rows) |
| `figures/`, `SHA256SUMS.txt`, `sha256_manifest.json` | Dark-plate artwork, captions, renderer, and file integrity manifests |

These commands verify local companion calculations and saved summaries; they do not execute external Lixiviant API jobs. Companion CSVs document these examples and are **not** upload-ready JSON requests. To prepare your own JSON request, review the [reference audit](https://lixiviant.ai/docs/modules/proteomics/plex-reference-audit/), [reference design](https://lixiviant.ai/docs/modules/proteomics/plex-reference-design/), [raw table intake](https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/), [input roles](https://lixiviant.ai/docs/inputs/), [endpoint reference](https://lixiviant.ai/docs/reference/), [MCP docs](https://lixiviant.ai/docs/mcp/), [quotes](https://lixiviant.ai/docs/quotes/), [pricing](https://lixiviant.ai/pricing/), and [input terms](https://lixiviant.ai/terms/).

## Sources and credit

- **Canonical Analysis:** https://lixiviant.ai/analyses/tmt-reference-channel-failure/
- Devon Kohler, Ting Huang, Meena Choi, Mateusz Staniak, Tony Wu, Deril Raju, Sicheng Hao, and Olga Vitek (2026). [MSstatsTMT 2.22.0 metadata](https://github.com/bioc/MSstatsTMT/blob/f19cc088e979b3b8d4b657de60778f9266055466/DESCRIPTION) (commit `f19cc088e979b3b8d4b657de60778f9266055466`, [Artistic-2.0](https://opensource.org/license/artistic-2-0)).
- Ting Huang et al. (2020). [MSstatsTMT study of isobaric labeling across multiple mixtures](https://doi.org/10.1074/mcp.RA120.002105). *Molecular & Cellular Proteomics* 19(10):1706-1723 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
- Deanna L. Plubell et al. (2017). [Extended TMT multiplexing and internal reference scaling](https://doi.org/10.1074/mcp.M116.065524). *Molecular & Cellular Proteomics* 16(5):873-890 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
- Olga Vitek and Tom Dunkley (2019). [MSV000084264 / PXD015258 (SPS-MS3)](https://doi.org/10.25345/C5C08Z) and [MSV000084266 / PXD015261 (MS2-only)](https://doi.org/10.25345/C53M2D). Both MassIVE records carry [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) and document the wider experiment; every measurement analyzed here came strictly from the teaching binary.

Lixiviant prepared the omission analysis, loading sensitivity checks, hypothetical five-plex layouts, and dark-plate figures.
