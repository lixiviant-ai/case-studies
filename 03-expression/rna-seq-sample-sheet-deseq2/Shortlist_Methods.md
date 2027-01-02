# How much of the twofold result follows from the design?

## Question and scope

Take the seven-library `pasilla` example from GEO GSE18508 (`bioc/pasilla` v1.43.0, LGPL). Fix each library's read layout: 1 of 3 single-read libraries and 2 of 4 paired-end libraries are treated. A single exchange trades opposite treatment labels within one layout, yielding 2 single-read exchanges and 4 paired-end exchanges. Use the source labels as the baseline for a controlled perturbation; the source labels do not authenticate an actual specimen's biological identity.

This exploratory sensitivity check compares ordinary group-mean counts per million (CPM) across the 8,148 genes with at least 10 counts in at least 3 libraries using an illustrative twofold reporting cutoff. Direction changes, magnitude-threshold crossings, and fitted differential-expression models (such as DESeq2) answer distinct questions; this note covers only the first two descriptive comparisons and assigns no frequencies or likelihoods to the 6 exchanges.

## Why a large starting gap can still be fragile

**For 265 of the 284 genes, the starting ratio alone rules out keeping a twofold gap in the original direction in all 6 exchanges.** With one exchange, 1/3 of the treated group and 1/4 of the control group change. The size of this perturbation matters when interpreting the results.

| Initially higher arm | Twofold genes | Minimum starting ratio compatible with keeping the original direction and a ≥2× gap in all six swaps | Below this necessary threshold | At or above it |
| :--- | ---: | ---: | ---: | ---: |
| Treated | 169 | 16/3 (about 5.333) | 157 | 12 |
| Untreated | 115 | 15/2 (7.5) | 108 | 7 |
| Total | 284 |  | 265 | 19 |

Both thresholds are tight for nonnegative CPM vectors. Even above these cutoffs, the actual distribution across libraries determines survival: all 19 remaining genes also fail to keep their original twofold direction in every scenario. The bounds below pertain strictly to ordinary mean CPM, these 2 read layouts, these group sizes (3 treated, 4 untreated), and these 6 swaps; they do not apply unchanged to other designs or summaries.

### Algebraic derivation

Compute each library's CPM using all 14,599 genes in its denominator. For a given retained gene, divide its 7 CPMs by their positive sum and write these fractions in original count-column order as

$$
(u_1,u_2,u_3,u_4,t_1,t_2,t_3).
$$

Let $s=t_1+t_2+t_3$ be the treated share. The treated and untreated means are proportional to $s/3$ and $(1-s)/4$, so a twofold treated advantage means $s\ge 3/5$ and a twofold untreated advantage means $s\le 3/11$. Exchanging $t_j$ for $u_i$ gives treated share $z_{ij}=s-t_j+u_i$.

Write $a$ and $b$ for the respective averages of the shares after the 2 single-read and 4 paired-end exchanges:

$$
a=s-t_1+(u_1+u_2)/2,\qquad b=s-(t_2+t_3)/2+(u_3+u_4)/2.
$$

For a treated advantage, the least favorable swap obeys

$$
\min z_{ij}\ \le\ (a+2b)/3
=\frac{1+s-(u_1+u_2)/2}{3}\ \le\ (1+s)/3.
$$

If all 6 shares are at least $3/5$, then $s\ge 4/5$, implying a starting treated-to-untreated ratio of at least $16/3$.

For an untreated advantage, the least favorable swap obeys

$$
\max z_{ij}\ \ge\ (a+b)/2
=\frac{1+2s-t_1}{4}\ \ge\ (1+s)/4.
$$

If all 6 shares are at most $3/11$, then $s\le 1/11$, implying a starting untreated-to-treated ratio of at least $15/2$.

These averages are algebraic bounds on extremes across the 6 exchanges, not a sampling model. Using different weights for the two inequalities is intentional, and cross multiplication covers any arm with zero mean (both baseline means are positive on the ordinary 284-gene list).

### Tightness and the distinction between two claims

Two constructed 7-library vectors show why universal failure is not a theorem about every possible 7-library dataset:

| Relative CPMs in the order above | Starting higher/lower ratio | Treated share after each of the 6 swaps | Result |
| :--- | ---: | ---: | :--- |
| (0, 0, 1, 1, 2, 3, 3) | 16/3 treated higher | 3/5 | Treated stays exactly twice as high |
| (3, 3, 2, 2, 1, 0, 0) | 15/2 untreated higher | 3/11 | Untreated stays exactly twice as high |

Using the actual layout averages, $\min(a,b)<3/5$ for all 169 treated-higher genes and $\max(a,b)>3/11$ for all 115 untreated-higher genes, so even the 19 genes clearing the coarse bound fail to preserve both direction and magnitude. Checking that each of the 284 genes actually falls below twofold in absolute magnitude at least once requires a separate enumeration across all 6 alternatives per gene, because a strong reversal alone fails direction while staying at least twofold. Under the common-layout-mix sensitivity definition (293 initial genes), 1 gene reverses strongly without ever falling below twofold.

## Change the threshold and rebuild the initial list

Zero survivors depends on the reporting cutoff. Holding the 8,148-gene filter and ordinary mean CPM fixed, we rebuilt the baseline list at three cutoffs and required the same direction and cutoff across all 6 single exchanges:

| Baseline and follow-up cutoff | Baseline list | Same direction in all 6 | Same direction and cutoff in all 6 |
| :--- | ---: | ---: | ---: |
| 1.5x | 846 | 592 | 31 |
| 2x | 284 | 244 | 0 |
| 3x | 105 | 97 | 0 |

The 31 survivors belong to the 846-gene baseline list at 1.5x. Lowering the threshold only for follow-up on the fixed 284-gene list asks a different question; each cutoff is a descriptive reporting choice with no multiple-testing adjustment.

## What the files measure

Both definitions retain the 8,148 genes with counts of at least 10 in at least 3 libraries while keeping full 14,599-gene column depths fixed. Ordinary means weight each library in an arm equally, whereas the common-layout-mix sensitivity analysis weights each condition's single-read mean by 3/7 and paired-end mean by 4/7. The positional error changes 2 layouts and uses positional layout labels for the common-mix calculation, placing it outside the 18 fixed-layout assignments.

The 18 fixed-layout assignments select 1 treated single-read library of 3 and 2 treated paired-end libraries of 4. For `FBgn0000071`, `check_sample_sheet_claims.py` checks all subsets in increasing size until a subset suffices: a subset succeeds for a claim only when every compatible assignment matching the source labels on that subset satisfies the claim, assuming unanimous agreement and independently established layouts and within-layout treatment totals. This conditional minimum for the proposed assignment does not count queries needed to resolve arbitrary conflicting answers.

| File in `shortlist_results/` | Interpretation |
| :--- | :--- |
| `scenarios.csv` | Compares each assignment with its own baseline; the first 2 counts cover all 8,148 genes and the last 4 partition the initial twofold list (284 ordinary; 293 common mix). |
| `membership.csv` | One row per initial shortlist member per definition (577 rows total); the last column indexes single exchanges with unsigned ratio below 2 following `scenarios.csv` numbering. |
| `shortlist.csv` | Summarizes the 4 mutually exclusive fates of the initial list, the count ever dropping below 2x in either direction, and the union of reversals out of 8,148. |
| `focal.csv` | Exact fraction and displayed treated-to-untreated ratios for FBgn0000071 plus treated IDs across all 19 scenarios per metric (38 rows total). |
| `confirmations.csv` | All minimum agreeing sets for direction, the twofold threshold, or complete assignment (21 rows total), with the worst compatible focal ratio. |
| `filters.csv` | Positional sensitivity across 4 count filters (`k` = 1, 3, 4, 7) for both metrics (8 rows total), including zero-arm counts among strong reversals. |
| `matrix_qc.csv` | Matrix dimensions, all-zero rows, and constant rows computed directly from the pinned source files (2 rows: full 7-library and 4-library confounded). |

In the neutral-ID example, `L02` maps to `untreated2` and `L03` maps to `treated1`, corresponding to `single_2`. The 46 genes at twofold or more after `single_2` comprise 26 keeping their original direction, 2 strongly reversed, and 18 newcomers outside the original 284 (while 256 of the original 284 fall below twofold). Keep the initial gene list fixed when reporting retention.

The scripts `check_sample_sheet_claims.py`, `verify_shortlist.py`, and `check_bounds.py` reproduce all calculations offline from the pinned source files: the first checks SHA-256 digests and integer scaling, the second recomputes CPMs and group means directly as fractions, and the third checks the 16/3 and 15/2 inequalities, equality examples, 18 entrants, and starting fold ratios (1.011, 1.006, 1.021) of the 3 all-six reversing genes.

**Data source:** Brooks et al. (2011), [Genome Research](https://doi.org/10.1101/gr.108662.110) (GEO GSE18508), packaged by Huber and Reyes in [Bioconductor pasilla 1.43.0](https://github.com/bioc/pasilla/tree/87f44574a7dfebb18c02655bb60571bf7334edba/inst/extdata) (LGPL). All label exchanges and sensitivity analyses are constructed examples.
