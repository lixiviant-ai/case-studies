# Why 3,139 paired RNA-seq calls fell to zero in GSE96583

[Read the canonical Lixiviant analysis](https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/)

We reanalyzed CD14+ monocyte pseudobulk counts from [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) Batch 2 ([Kang et al., 2018](https://doi.org/10.1038/nbt.4042)). Across 10,029 tested genes, 3,139 met ordinary 5% Benjamini-Hochberg (BH) with all eight donor pairs. Leaving out any one pair returned 0 BH calls every time, across all eight size-factor refits and all eight fixed-factor runs.

Across all eight refits, 3,129 of the original 3,139 genes kept raw p < 0.05. Of those, the same 2,420 genes reached the smallest possible two-sided p-value (1/64) in every refit. All 3,139 kept the sign of their mean paired difference, and ISG15, IFIT1, MX1, and STAT1 stayed strictly positive in every retained pair.

These are retrospective sensitivity calculations under an assumed uniform within-pair sign-flip model on a reused 10,029-gene family from separate control and IFN-beta pools (GSM2560248 and GSM2560249). Processed count tables cannot validate laboratory randomization or exclude shared processing effects, and the eight omissions share observations.

![Two panels for 10,029 GSE96583 CD14+ monocyte genes tested by paired sign-flips and 5% BH. Left: full-family single-run counts at raw p at or below 1/64 against the 3,135-gene cutoff. All 8 pairs reach 3,139 (+4 margin), while each refitted omission (Pairs 1 to 8, D101 to D1488) reaches 2,565 to 2,852 (283 to 570 short). Right: original 3,139 baseline calls tracked across all 8 refits. All 3,139 keep their mean sign, 3,129 keep raw p below 0.05 in every refit, and 2,420 reach the 1/64 minimum in every refit, yet 5% BH calls fall to 0 in every refit and fixed-factor run.](figures/paired-donor-omissions-hero.png)

## Verify locally in under a minute

Use Python 3.10 or newer inside this directory. These commands use only the Python standard library and make zero network calls:

```powershell
python -B scripts/check_donor_claims.py
python -B scripts/toy.py
python -B scripts/bh_margin.py examples/toy_omit_1.csv --expected-m 10
python -B scripts/bh_margin.py examples/toy_omit_8.csv --expected-m 10
python -B scripts/bh_margin.py tables/gene_tails.csv --expected-m 10029
```

The standalone verification script `scripts/check_donor_claims.py` recomputes ordinary 5% BH from stored per-gene integer tail counts across all 23 fixed-family runs (230,667 gene decisions: 170,493 main plus 60,174 reassignment) and 8 refiltered comparisons (78,364 eligible checks). It also tests the fixed-input deletion inequality derived below on 18,550 small-integer deletion cases with zeros and ties. The two seven-pair toy files return 0 and 4 calls, and the final command confirms 3,139 baseline calls. Re-verifying raw counts, normalization factors, directions, and upstream SHA-256 digests requires the matrix rebuild below.

## Where the cutoff came from

For m tests at level 0.05, ordinary BH finds the largest rank k with sorted p-value at most 0.05 * k / m and rejects the first k hypotheses ([Benjamini & Hochberg, 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)). At each observed p-value, the last tied rank is the largest cumulative count for that group, requiring at least ceil(m * p / 0.05) genes to qualify directly. Because later groups can carry earlier ones through, every distinct p-value must be checked.

| Observed tier (10,029 tests) | Raw p | At or below | Required | Margin |
| :--- | :--- | ---: | ---: | ---: |
| Eight pairs, first group | 1/128 | 2,464 | 1,568 | +896 |
| Eight pairs, second group | 1/64 | 3,139 | 3,135 | +4 |
| Closest seven-pair refit (omit pair 5, D1039) | 1/64 | 2,852 | 3,135 | -283 |

Reversing every donor sign preserves the absolute sum. With eight pairs (256 assignments), the minimum two-sided p-value is 2/256 = 1/128; with seven pairs (128 assignments), it doubles to 2/128 = 1/64. All 2,464 original first-group calls reach 1/64 in every fixed-factor run; under refitting, the same 2,420 reach 1/64 every time. The four-gene margin at 1/64 applied only to the additional 675 baseline calls.

**Keep the populations separate.** Omitting pair 5 (D1039) places 2,852 genes across the full 10,029-gene family at 1/64: 2,433 from the original first group, 191 from the second (2,624 original calls), and 228 outside the original 3,139 calls, intersecting the all-eight-refit 3,129 set in 2,623 genes. By contrast, 3,129 and 2,420 track only the original 3,139 calls across all eight refits.

No later group qualifies. At eight pairs, 3/128 requires 4,702 genes against 4,193 with raw p < 0.05. At seven pairs, 1/32 requires 6,269 genes against at most 4,029 with raw p < 0.05.

| Quantity | Eight pairs | Fixed omissions | Refitted omissions |
| :--- | ---: | ---: | ---: |
| Full-family genes with raw p < 0.05 per run | 4,193 | 3,654 to 3,999 | 3,654 to 4,029 |
| Original 3,139 with raw p < 0.05 per run | 3,139 | 3,139 | 3,134 to 3,139 |
| Original 3,139 with raw p < 0.05 in every omission | Reference | 3,139 | 3,129 |
| Original 3,139 at raw p = 1/64 min. in every omission | Reference | 2,464 | 2,420 |
| Original 3,139 keeping mean sign in every omission | Reference | 3,139 | 3,139 |
| Ordinary 5% BH calls per run | 3,139 | 0 | 0 |

The [marker table](tables/markers.csv) supplies a descriptive effect-size check inspected after seeing results: for ISG15, the mean paired difference on the log2(1 + normalized count) scale rises from 7.72 at baseline to 8.06 in refit 4 (omitting D1016), while its BH-adjusted p-value rises from 0.031799 to 0.058362.

### Controls

**Change the p-value grid only.** Rounding every baseline raw p-value upward to the 1/64 grid (keeping exact multiples) preserves all 3,139 calls identically. The [arithmetic controls](tables/controls.csv) also hold the 10,029 original p-values fixed and append hypothetical tests with p = 1: adding 15 reaches the 10,044-gene limit for Tier 2 (1/64-tier adjusted p = 0.049996, 3,139 calls), while adding 16 (10,045 total, 1/64-tier adjusted p = 0.050001) drops all 675 Tier 2 calls, cutting the total from 3,139 to 2,464.

**Reapply the count filter to 14 samples.** Re-applying >= 10 total UMIs and >= 3 nonzero samples leaves 9,497 to 9,923 eligible genes across [tables/refiltered.csv](tables/refiltered.csv) (78,364 checks) and still returns 0 BH calls in every refit. Because deleting samples cannot increase totals or positive sample counts, genes positive in all 14 samples stay eligible and leave each refit's normalization reference set unchanged. In omission 6 (D1244), SLX4IP drops to 7 total counts (< 10) and leaves the family, changing the 1/64 count from 2,624 to 2,623 against 3,047 needed.

**Try a ten-gene synthetic example.** In [examples/toy_differences.csv](examples/toy_differences.csv), A, B, and C are strictly positive across all eight pairs; D has seven values of +2 and one value of -1 at pair 8; E through J alternate equal positive and negative values (p = 1 in every comparison). Four genes keep raw p < 0.05 in all three scenarios:

| Pairs retained | A, B, C raw p | D raw p | Ordinary 5% BH calls |
| :--- | :--- | :--- | ---: |
| All 8 pairs | 1/128 | 1/64 | 4 |
| Omit pair 1 | 1/64 | 1/32 | 0 |
| Omit pair 8 | 1/64 | 1/64 | 4 |

At ranks 3 and 4, the 5% BH line sits at 0.015 and 0.020. Omitting pair 1 misses both ranks, whereas omitting pair 8 puts all four genes at 1/64 = 0.015625 and qualifies them together at rank 4 (adjusted p = 5/128). Regenerate with `python -B scripts/toy.py --out replayed/examples`.

## Analytical derivation of the fixed-input deletion bound

For equally weighted exhaustive two-sided absolute-sum sign flips on unchanged paired differences, deleting any single pair j satisfies:

```text
p(omit j) <= min(1, 2 * p)
```

**Derivation:** Across n paired differences (2^n uniform sign assignments), let S be the original observed sum and x be the deleted difference from pair j. Suppose one of the 2^(n-1) reduced sign assignments produces signed sum u with abs(u) >= abs(S - x), placing it in the reduced two-sided tail. Reinserting x with either +x or -x gives at least one full-cohort extension reaching abs(S), because the triangle inequality yields:

```text
max(abs(u + x), abs(u - x)) = abs(u) + abs(x) >= abs(S - x) + abs(x) >= abs(S).
```

Distinct reduced sign vectors map to distinct full-cohort extensions. The full tail therefore contains at least as many sign assignments as the reduced tail, while the full sign space is twice as large, giving p(omit j) <= 2 * p (and trivially <= 1). Equality holds whenever all differences share a strict sign. Because every baseline call here starts at raw p <= 1/64, every baseline call stays at or below 1/32 < 0.05 under fixed-factor deletion.

Two corollaries follow under fixed differences:

1. If deleting x caused a nonzero sum S to cross or reach 0, then abs(x) >= abs(S). Every reduced sign vector would extend into the original tail, forcing p >= 1/2, so fixed-input direction retention holds whenever p < 1/2.
2. For a fixed family of m genes, let k be the **total number of hypotheses rejected by ordinary BH at level 0.025**. Whenever k > 0, all k p-values are at most 0.025 * k / m, so after any single fixed-input deletion all k stay at or below 0.05 * k / m and remain rejected at 5% BH. Here k = 0 because the smallest baseline adjusted p-value is 0.031799 > 0.025.

Size-factor refitting alters retained differences, so this bound does not govern refits; the all-eight-refit intersection of 3,129 is empirical.

## One gene, two sensitivity checks

For C1QB, pair 2 (D107) has counts of 0 in both control and stimulated monocytes while the other seven pairs have positive differences. Under fixed size factors, removing pair 2 halves both tail count and denominator (4/256 to 2/128), keeping raw p = 1/64 unchanged. Of the 3,139 baseline genes at or below 1/64, 574 left the group and 133 entered from outside (net -441), lowering the cumulative count to 2,698 and raising BH-adjusted p from 0.049921 to 0.058081 (0.058060 under refitting).

Restore all eight pairs for the second check. We reused the published 61-cell JUN boundary reassignment from the [pseudobulk label double-dipping study](https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/) (distinct from its 75-cell C1QB scenario):

| All 8 pairs retained | At or below 1/64 | C1QB raw p | C1QB BH adj. p | 5% BH calls |
| :--- | ---: | :--- | ---: | ---: |
| Original labels | 3,139 | 1/64 | 0.049921 | 3,139 |
| 61-cell JUN move, fixed factors | 3,149 | 1/64 | 0.049763 | 3,149 |
| 61-cell JUN move, refit factors | 3,127 | 1/64 | 0.050113 | 2,467 |

With refitting, 79 genes left raw p <= 1/64 and 67 entered (net change -12), shifting the count from 3,139 (4 above 3,135) to 3,127 (8 below 3,135) and leaving only 2,467 calls at 1/128. Relative to baseline, 682 genes lost a call and 10 gained one. Of the 682 genes that lost a call, 565 kept their raw p-value. Of those, 196 also kept all 16 original counts, including C1QB. The four-way partition below separates normalization effects from multiple-testing rank shifts:

| Among 682 lost calls (`jun61_refit`) | Same raw p | Changed raw p | Total |
| :--- | ---: | ---: | ---: |
| All 16 counts identical | 196 | 10 | 206 |
| At least one count changed | 369 | 107 | 476 |
| Total | 565 | 117 | 682 |

Compare C1QB with TBRG4: both kept all 16 raw counts identical, yet C1QB stayed at raw p = 1/64 while TBRG4 shifted from 1/128 to 3/128 after size factors were refitted. Identical raw counts do not guarantee identical normalized differences when other genes alter sample size factors.

![Two separated panels tracking C1QB (10,029 GSE96583 monocyte genes, raw p fixed at 1/64) against the 0.05 BH cutoff. Top: omitting zero-zero pair 2 (D107) with fixed size factors leaves raw p at 1/64 (4/256 to 2/128), shifts genes at or below 1/64 from 3,139 to 2,698 (net -441: 574 left, 133 entered), and raises BH-adjusted p from 0.049921 (called) to 0.058081 (not called). Bottom: separate all-8-pair check after a 61-cell JUN boundary reassignment, zoomed near 0.05. C1QB keeps all 16 counts and raw p = 1/64; BH-adjusted p shifts from 0.049921 (original, 3,139 calls) to 0.049763 (fixed, 3,149 calls) and 0.050113 (refit, 2,467 calls).](figures/paired-donor-c1qb-rank-square.png)

Published 74-cell and 177-cell CXCL16 reassignments in [tables/reassignments.csv](tables/reassignments.csv) yield 3,138 refit calls (73 lost, 72 gained; 1/64-tier adj. p = 0.049937) and 2,473 refit calls (682 lost, 16 gained; 1/64-tier adj. p = 0.050081). These targeted sensitivity edits do not estimate annotation error rates.

## Apply `bh_margin.py` to your own gene table

Supply any CSV with one full-precision unadjusted p-value per tested hypothesis in column `p` (decimal or fraction strings):

```powershell
python -B scripts/bh_margin.py examples/family.csv --alpha 1/20 --expected-m 8
```

Find the last row with `qualifies_here` equal to 1. Its cumulative count is the number of BH calls. If there is no such row, the count is zero. Use `--column NAME` for another header and set `--expected-m` to your tested family size (`examples/family.csv` returns 3 of 8 calls). `rejected_by_BH` includes earlier tiers carried through by a later qualifying rank. A shortlist of called genes, rounded decimals, or a weighted procedure cannot recover ordinary unweighted BH on the original family.

## Full matrix rebuild and dark-plate figure rendering

Install the pinned packages in [requirements.txt](requirements.txt) (verified byte-exact across Windows Python 3.13.5 / NumPy 2.4.0 / SciPy 1.17.0 / statsmodels 0.15.0 / pandas 2.3.3 and the pinned NumPy 2.3.5 / pandas 2.2.3 environment). Keep assertions enabled (do not pass `-O`):

```powershell
python -m pip install -r requirements.txt
python -B scripts/reproduce.py --download
python -B scripts/check_donor_claims.py replayed
python -B scripts/render_figures.py
```

Only `--download` accesses GitHub to fetch the [four checksum-pinned matrices](https://github.com/lixiviant-ai/case-studies/tree/61497b3f1d1135611f0cc9576b4fdbd479671489/03-expression/scrna-pseudobulk-label-double-dipping/results) at commit `61497b3f1d1135611f0cc9576b4fdbd479671489`. Pass `--inputs PATH` for a fully offline rebuild. See [figures/README.md](figures/README.md) and [figures/Captions.md](figures/Captions.md) for font setup (`LIXIVIANT_FONT_DIR`) and panel-to-table lineage.

We selected this reconstruction retrospectively to match the earlier study's 3,139 baseline total and selected examples; equal totals alone do not establish gene-by-gene identity with a prior service run. Sample size factors were computed directly in Python by exponentiating each sample's median log ratio to gene geometric means over genes positive in all included samples (5,017 baseline; 5,019 to 5,472 across refits). Paired differences of log2(1 + count / size factor) were rounded to integer billionths (10^9) before exhaustive two-sided absolute-sum enumeration, matching a 1e-11 floating-point enumeration and SciPy 1.17.0 on the rounded inputs; BH decisions matched identically across exact `Fraction`, SciPy 1.17.0, and statsmodels 0.15.0 over 230,667 fixed-family and 78,364 refiltered checks.

In [tables/gene_tails.csv](tables/gene_tails.csv), `p` is the baseline raw p-value and the 23 run columns hold integer two-sided tail counts: divide `fixed1` through `fixed8` and `refit1` through `refit8` by 128, and divide `full` plus the six named reassignment columns by 256. `jun61_same_16_counts` flags equality of all 16 original and JUN-scenario counts, and the eight bits after `b` in `refilter_mask` flag eligibility after omitting pairs 1 through 8.

## Public Lixiviant workflow routing

All calculations here used ordinary p-value Benjamini-Hochberg locally; no human GSE96583 matrices were uploaded and no hosted job was run. For eligible non-clinical donor studies with a declared assignment plan and prespecified family, inspect [`expression.donor.inference`](https://lixiviant.ai/docs/modules/expression/donor-inference/) alongside [Lixiviant MCP](https://lixiviant.ai/docs/mcp/), [quote guide](https://lixiviant.ai/docs/quotes/), and [research-only terms](https://lixiviant.ai/terms/). The workflow lists five credits per run, treats the sign law as a user declaration, supports TMM or median-of-ratios normalization and pathway analysis up to 5,000 GMT pathways, and includes alternative false-discovery decision modes documented on its workflow page.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/
- **Companion Analyses:**
  - Pseudobulk label double-dipping: https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/
  - Four-pair airway donor limits: https://lixiviant.ai/analyses/airway-paired-donors/
  - Same-hits enrichment background: https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflows:**
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
  - `expression.complete.pseudobulk`: https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Upstream Baseline Software:** SciPy 1.17.0 (https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html, https://doi.org/10.1038/s41592-019-0686-2), statsmodels 0.15.0 (https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html, https://doi.org/10.25080/majora-92bf1922-011), PyDESeq2 0.7.0 (https://github.com/owkin/PyDESeq2, https://doi.org/10.1093/bioinformatics/btad547), R DESeq2 1.54.1 (https://bioconductor.org/packages/DESeq2/, https://doi.org/10.1186/s13059-014-0550-8)
- **Primary Dataset & License:** Kang et al. (2018), GEO GSE96583 Batch 2 (GSM2560248, GSM2560249) (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583, DOI https://doi.org/10.1038/nbt.4042, Open NCBI GEO public dataset https://www.ncbi.nlm.nih.gov/home/about/policies/)
