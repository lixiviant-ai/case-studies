# AGENTS.md: Operational Guide for Automated Agents

This guide directs coding agents and bioinformatics assistants verifying, replaying, and routing questions from the `paired-sign-flip-symmetry` companion folder without mixing randomization protocols, conflating sharp-null validity with population mean testing, or submitting restricted human data.

## 1. Hard Scientific and Compliance Guardrails

1. **Separate sharp-null randomization from observational sign-symmetry models:** Under Fisher's sharp null, independent fair within-pair randomization justifies all 2^n assignments with no separate population symmetry assumption (Rosenbaum, 2002; Rosenbaum, 2010; Branson and Bind, 2019). Restricted designs must enumerate only their permitted placements with true probabilities: holding six synthetic +1 differences fixed shifts the exact two-sided p-value from 0.03125 (2/64 independent) to 0.10 (2/20 mandatory 3-left balance, C(3,j)^2 histogram) to 1 (2/2 shared pair), while misapplying 64 patterns raises the 5% rejection probability for these fixed outcomes from 0% to 10% (balanced) and 100% (solely for the duplicated shared-pair control). Fixed-order observational pairs require joint sign-flip invariance across every coordinate subset under the null (Winkler et al., 2014).
2. **Keep every synthetic boundary caveat attached to its number:**
   - Label every benchmark in this folder as **synthetic** teaching fixtures.
   - Bind **53.1442%** (531,442/1,000,000) tightly to six independent draws from the **constructed mean-zero population** (+1 with probability 0.9, -9 with probability 0.1) evaluated as a **test of the mean alone** (never an empirical proteomics error rate).
   - Label the **100%** (2/2) invalid 64-pattern rejection probability for Protocol 3 (shared pair) as an **extreme conditional control** (six duplicated readings inheriting one randomized pair).
   - Label the **P04 D1** edit (changing one synthetic log2 intensity from B = 16.875 to 17.125 with A = 17; P04 moves from 2/64 to 6/64; BH calls fall from 4/6 at 0.046875 to 0/6 with BH-adjusted p = 0.0625 for P01-P03 and 0.1125 for P04) as a **deliberate one-value sensitivity check**.
   - Label the **n = 6 BY impossibility** (m >= 3, 0.05/H_3 = 3/110, about 0.02727 < 1/32), the **9-pair 1,000-protein 584/585 BY crossing** (584 at 1/256 gives 0 calls at adjusted 0.0500686996; 585 selects 585 at 0.0499831120), and minimum donor-pair counts (6 to 9 across m = 1 to 10,000 in `tables/resolution.csv`) as **arithmetic best-case resolution floors**, never power calculations. Note independence or positive regression dependence on the subset of true nulls (PRDS) are standard sufficient conditions for BH control.
3. **Preserve SciPy folding, library defaults, statistics, and zero-handling semantics:** In SciPy 1.17.0, `permutation_test` doubles the smaller inclusive tail of the supplied statistic (capped at 1): folding with `abs(np.sum(x))` under `two-sided` yields 0.03125 on `[1, 1, 1, 1, 1, 1, -6]` (true 1) and 0.375 on `[1..7, -20]` (true 0.859375); pass `np.sum` with `two-sided` or `abs(sum)` with `greater`. On `[1, 2, 3, 4, 5, 6, 7, -20]` (256 signs), exact two-sided p-values are 18/256 (0.0703125, sign), 50/256 (0.1953125, Wilcoxon), and 220/256 = 55/64 (0.859375, linear sum). On the zero-containing vector `[1, 1, 1, 1, 1, 0]`, exact linear-sum p is 4/64 = 1/16 = 0.0625. On base six-protein p-values, SciPy `false_discovery_control` defaults to BH (4 calls) while statsmodels `multipletests` defaults to Holm-Sidak `hs` (0 calls); specify `bh`/`by` or `fdr_bh`/`fdr_by` explicitly so matched methods agree within 10^-14.
4. **Distinguish local offline verification from hosted jobs:** We checked six single-analyte examples (the one-pair fixture tested a pre-averaged contrast rather than detecting technical repeats automatically) and the original six-protein panel under BH and BY on a local build of `proteomics.paired-randomization.v1` (version 1.0.0). Both panel runs returned coinciding tail counts of 2, 2, 2, 2, 4, and 64 out of 64; BH selected P01-P04 and BY returned a resolved empty set. Zero hosted API jobs were executed, and the balanced 20-placement design, skewed population, and edited panel were separate Python calculations.
5. **Enforce research-only upload terms:** Review [Lixiviant Terms](https://lixiviant.ai/terms/) before touching any upload route. Identifiable records, clinical or health data, personal genomes, and controlled-access collections must stay off the service.

## 2. Zero-Login Local Verification Commands

Run these read-only checks inside this directory with Python 3.10+ (zero API keys):

```powershell
python -B check_sign_flips.py
python -B check_sign_flips.py --pairs 6 --proteins 1000
python -B check_sign_flips.py --pairs 9 --proteins 1000
```

Run the optional SciPy 1.17.0 / statsmodels 0.15.0 comparison on Python 3.11+ (`python -m pip install -r requirements-comparison.txt`, which pins `numpy==2.3.5` and `scipy==1.17.0`; tested on Python 3.13.5), rebuild `explore.html`, or re-render both dark-plate figures (setting `LIXIVIANT_FONT_DIR` to Inter and Source Serif 4 fonts):

```powershell
python -B compare_python.py
python -B make_explorer.py
python -B render_figures.py
```

## 3. Public Lixiviant Workflow Routing

Browse workflow contracts with zero API key via [Lixiviant MCP](https://lixiviant.ai/docs/mcp/) or [Quote Guide](https://lixiviant.ai/docs/quotes/). Cite only the conservative documented public envelope below and obtain a deterministic upfront quote plus user confirmation before accepting any paid run.

| Analytical question | Public workflow ID | Documented public envelope | Indicative credits | Exact documentation URL |
| :--- | :--- | :--- | ---: | :--- |
| Exact paired sign-flip test for a single analyte or prespecified protein panel under independent fair pairing | `proteomics.paired-randomization.v1` | Single analyte: 1 to 16 pairs; Panel: 3 to 16 shared donors, 1 to 10,000 proteins (BH or BY, default BY) | 5 | https://lixiviant.ai/docs/modules/proteomics/paired-randomization/ |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-sign-flip-symmetry/
- **Lixiviant Workflows:**
  - `proteomics.paired-randomization.v1`: https://lixiviant.ai/docs/modules/proteomics/paired-randomization/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Related Analyses:** [Paired Airway Donors](https://lixiviant.ai/analyses/airway-paired-donors/), [TMT Reference-Channel Failure](https://lixiviant.ai/analyses/tmt-reference-channel-failure/)
- **Upstream Baseline Software:** SciPy 1.17.0 ([`permutation_test`](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.permutation_test.html), [`binomtest`](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.binomtest.html), [`wilcoxon`](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.wilcoxon.html), [`false_discovery_control`](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.false_discovery_control.html)), statsmodels 0.15.0 ([`multipletests`](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html))
- **Primary Method Sources & Synthetic Fixtures:** [Rosenbaum (2002)](https://doi.org/10.1007/978-1-4757-3692-2), [Rosenbaum (2010)](https://doi.org/10.1198/jasa.2010.tm09570) ([Section 2.2, p. 694 PDF](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Design.pdf#page=3)), [Winkler et al. (2014)](https://doi.org/10.1016/j.neuroimage.2014.01.060), [Branson and Bind (2019) PMC6027661](https://pmc.ncbi.nlm.nih.gov/articles/PMC6027661/) (DOI 10.1177/0962280218756689), [Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x), [Benjamini and Yekutieli (2001)](https://doi.org/10.1214/aos/1013699998); synthetic companion tables distributed under the repository [MIT License](https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE).
