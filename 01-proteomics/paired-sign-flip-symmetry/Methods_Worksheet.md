# What could have switched in this paired study?

Use the allocation record and analysis plan. Keep real study details in your approved research environment. This worksheet requires no upload.

## Before calculating

| Write down | Ask the person who ran the study |
| :--- | :--- |
| The contrast and target | Which is B, which is A, and on what scale? Are we testing no effect on any unit, a model of symmetric differences, directional frequency, or just a mean? |
| The assignment unit | Which observations had their own assignment? Which readings, proteins, aliquots, or time points necessarily inherited a label? |
| Allowed assignments | Could any one pair switch while every other assignment stayed fixed? What was the probability conditional on all the others? Was balance mandatory, or merely observed? |
| Study records | Where are the allocation sheet, blocking variables, condition order, grouping, and any exclusions recorded? |
| Data preparation | Was the primary endpoint defined before labels were inspected? Would a label swap change normalization, imputation, exclusions, or feature selection? Can you justify keeping it fixed under the null, or must you repeat it under each permitted assignment? |
| Missing data | Are both sides available for every included pair? Could selection or missingness reveal the labels? Document exclusions, rounding, zeros, and the stable ordering of pairs. |
| Testing plan | Which statistic, alternative, tail equality rule, family, adjustment, and level were fixed? How will you report effect sizes and uncertainty? |
| Sparse-panel check (optional) | Could this procedure ever report exactly one protein? For complete rows, equally likely independent sign flips, the ordinary two-sided absolute-sum test with inclusive ties, and 1,000 proteins at 5% BY, 16 pairs permit either zero rejections or at least five. Exactly one rejection first becomes possible at 19 pairs, outside the documented 16-donor limit. These bounds describe possible rejection counts; estimating power requires further assumptions. |

## Pick a justification

- **Restricted or weighted randomization (e.g., 20 balanced placements).** Use the actual set of permitted allocations with its true probabilities, preserving blocking and balance (`tables/assignments.csv`). Do not guess probabilities from a histogram of the data.
- **Independent fair randomized pairs (2^n patterns).** Under Fisher's sharp null, use one independent swap per pair (probability 1/2 per side) and move every feature or repeat attached to that pair together (Rosenbaum, 2002; Rosenbaum, 2010; Branson and Bind, 2019). Keep scientific scope conditional on the experimental design.
- **Technical repeats of one assignment (2 patterns).** Use one common swap rather than inflating pair count across duplicated readings. If you summarize repeats, define that summary and its weighting in advance; multiple readings can improve measurement precision without adding new assignments.
- **Observational change (model-based sign invariance).** Specify why the whole null vector is invariant to the chosen swaps (Winkler et al., 2014). Independent differences symmetric about 0 suffice for the full sign set. Ask whether time trends, order effects, or shared batches undermine sign invariance and how the analysis accounts for them; a generic adjustment cannot guarantee that symmetry holds, and a small sample cannot establish it.
- **Mean-only target or missing allocation record.** Describe the contrasts and obtain an appropriate analysis for the actual sampling or randomization scheme before asserting exactness (`tables/skew_null.csv` shows a 53.1442% rejection rate on six independent draws from a constructed mean-zero population when unrestricted flips are treated as a test of the mean alone). A sign-count test answers a directional question and cannot replace a test of the mean.

## Copy only the paragraph that fits

**Restricted randomization**

> The protocol allowed [N] placements under [constraints]. We used the assignment probabilities specified by [protocol or randomization record]. Under Fisher's sharp null of no effect on any unit, we recomputed [signed statistic] and [label-dependent steps] for each permitted placement. The two-sided p-value was the sum of the probabilities of placements whose absolute statistic equaled or exceeded the observed magnitude. For equally likely placements, this reduces to the extreme count divided by [N].

**Independent randomization**

> We defined each difference as [B] minus [A] on [scale]. Within each of [n] matched pairs, treatment B was assigned independently with probability 1/2 per side. Under Fisher's sharp null that treatment affects no unit, we enumerated all [2^n] equally likely assignments, moving all [features or repeated measures] of each assignment unit together. We counted absolute sums at least as large as observed (inclusive of ties) and divided by [2^n], handling [missingness, zeros, and preprocessing] under [rule].

**Model-based sign symmetry**

> The observations followed a fixed [describe order] sequence. For [scientific reasons], we modeled the null joint vector of [defined differences] as invariant under coordinatewise sign flips of [independent units or allowed blocks] (Winkler et al., 2014). We enumerated [group and size, e.g., 2^n] using [statistic, two-sided tail, and inclusive tie rule]. Inference stays conditional on that model and does not by itself identify a causal treatment effect.

**Panel addition, only where relevant**

> We prespecified [m] proteins using [rule] and analyzed [n] complete donor pairs in a common order. Each allowed assignment moved all measurements for a donor together. We adjusted valid marginal p-values using [BH or BY] at [level]. Our justification for the correction was [state the dependence assumptions and supporting rationale]. We recorded unresolved outcomes and their reasons separately.

Independence or positive regression dependence on the subset of true nulls (PRDS) are standard sufficient conditions for BH control. BY allows arbitrary dependence among valid p-values. Shared donor signs alone do not establish PRDS.

Report the estimated contrasts, exact denominators, and units alongside every test decision; if any design premise stays open, state which claims depend on it.

## References

- Branson Z, Bind M-A (2019). [Randomization-based inference for Bernoulli trial experiments and implications for observational studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC6027661/). *Statistical Methods in Medical Research* 28, 1378–1398. DOI 10.1177/0962280218756689.
- Rosenbaum PR (2002). [Observational Studies, second edition](https://doi.org/10.1007/978-1-4757-3692-2). Springer.
- Rosenbaum PR (2010). [Design sensitivity and efficiency in observational studies](https://doi.org/10.1198/jasa.2010.tm09570). *Journal of the American Statistical Association* 105, 692–702. [Section 2.2, p. 694](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Design.pdf#page=3).
- Winkler AM et al. (2014). [Permutation inference for the general linear model](https://doi.org/10.1016/j.neuroimage.2014.01.060). *NeuroImage* 92, 381–397.
