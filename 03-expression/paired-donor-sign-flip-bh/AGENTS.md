# AGENTS.md: Operational Guide for Automated Agents

This guide directs coding agents and scientific assistants auditing, verifying, and routing questions from the `paired-donor-sign-flip-bh` companion folder without conflating denominators, overclaiming seven-pair failure, or uploading restricted human data.

## 1. Hard Scientific and Compliance Guardrails

1. **Keep the populations and raw-p denominators strictly separate:** Never conflate 3,129 (all-eight-refit intersection of original 3,139 calls keeping raw p < 0.05; 10 distinct genes accounting for 13 misses to 1/16), 2,420 (all-eight-refit intersection of original calls hitting the 1/64 minimum every time; 2,464 under fixed factors), 3,134 to 3,139 (per-refit survival among the original 3,139), 2,852 (pair-5 single-run full-family count at 1/64: 2,624 original calls plus 228 outside 3,139, intersecting 3,129 in 2,623), and 3,654 to 4,029 (full-family genes with raw p < 0.05 per refit; 3,654 to 3,999 fixed).
2. **Keep the four analysis regimes and the 682 JUN losses distinct:** Separate (a) fixed-factor leave-one-pair-out omissions (m = 10,029), (b) refit-factor omissions (m = 10,029), (c) 14-sample refiltered families (m = 9,497 to 9,923, 78,364 checks; pair 6 removes SLX4IP, moving 2,624 to 2,623), and (d) all-eight-pair cell-label reassignments (61-cell JUN, 74-cell CXCL16, 177-cell CXCL16, distinct from the prior study's 75-cell C1QB scenario). In `jun61_refit`, of 682 lost calls, 565 kept their raw p-value and 196 of those also kept all 16 original counts (206 lost calls kept all 16 counts overall, including 10 such as TBRG4 whose raw p changed after refitting).
3. **Never claim seven pairs generally fail or that biology disappeared:** Seven pairs allow a minimum two-sided raw p-value of 1/64 < 0.05, and `scripts/toy.py` yields 4 of 10 BH calls when omitting pair 8. Every canonical interferon marker (ISG15, IFIT1, MX1, STAT1) remains strictly positive in every retained pair across all 16 omission runs, and ISG15's mean log2(1 + normalized count) difference rises from 7.72 to 8.06 in refit 4 (omitting D1016) while adjusted p rises from 0.031799 to 0.058362.
4. **Preserve analytical-bound boundaries:** The fixed-input inequality p(omit j) <= min(1, 2p) and its 0.025 to 0.05 BH corollary (where k is the total rejected by BH at level 0.025) hold only when retained pair differences are unchanged. Size-factor refitting alters retained differences, so the 3,129 and 2,420 refit intersections are empirical.
5. **Never upload human donor files or claim a hosted run on GSE96583:** Review [Lixiviant Terms](https://lixiviant.ai/terms/) before touching any upload route. All GSE96583 matrices in this companion were analyzed strictly offline with ordinary p-value BH; `expression.donor.inference` was not executed on GSE96583 here (it treats the sign law as a user declaration and includes alternative false-discovery decision modes documented on its workflow page). Separate control and IFN-beta pools (GSM2560248 and GSM2560249) cannot validate within-pair randomization from count tables alone.

## 2. Zero-Login Local Verification Commands

Run these read-only checks inside this directory with Python 3.10+ standard library only (zero API keys, zero network calls):

```powershell
python -B scripts/check_donor_claims.py
python -B scripts/toy.py
python -B scripts/bh_margin.py tables/gene_tails.csv --expected-m 10029
```

To rebuild all 9 CSV tables from the 4 checksum-pinned upstream matrices at `lixiviant-ai/case-studies` commit `61497b3f1d1135611f0cc9576b4fdbd479671489` and re-render both dark-plate figures:

```powershell
python -B scripts/reproduce.py --inputs "<path-to-pinned-csv-dir>" --out replayed
python -B scripts/check_donor_claims.py replayed
python -B scripts/render_figures.py
```

## 3. Public Lixiviant Workflows and Exact Routing

Browse workflow contracts with zero API key via [Lixiviant MCP](https://lixiviant.ai/docs/mcp/) or [Quote Guide](https://lixiviant.ai/docs/quotes/). Always obtain a deterministic upfront quote and explicit user confirmation before accepting any paid run on eligible non-clinical inputs ([Pricing](https://lixiviant.ai/pricing/)).

| Analytical question | Public workflow ID | Indicative credits | Exact documentation URL |
| :--- | :--- | ---: | :--- |
| Paired or block-stratified donor inference (TMM / median-of-ratios, up to 5,000 GMT pathways) | `expression.donor.inference` | 5 | https://lixiviant.ai/docs/modules/expression/donor-inference/ |
| Bulk differential expression completeness screen | `expression.complete.bulk` | 5 | https://lixiviant.ai/docs/modules/expression/complete-bulk/ |
| Bulk expression sensitivity audit | `expression.audit.bulk` | 10 | https://lixiviant.ai/docs/modules/expression/audit-bulk/ |
| Expression matrix schema and design intake | `expression.intake` | 1 | https://lixiviant.ai/docs/modules/expression/intake/ |
| Pseudobulk differential expression completeness screen | `expression.complete.pseudobulk` | 10 | https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/ |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/
- **Lixiviant Workflows:**
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
  - `expression.complete.pseudobulk`: https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/
- **Upstream Baseline Software:** SciPy 1.17.0 (https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html), statsmodels 0.15.0 (https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html), PyDESeq2 0.7.0 (https://github.com/owkin/PyDESeq2), R DESeq2 1.54.1 (https://bioconductor.org/packages/DESeq2/)
- **Primary Dataset & License:** Kang et al. (2018), GEO GSE96583 Batch 2 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583, DOI https://doi.org/10.1038/nbt.4042, Open NCBI GEO public dataset https://www.ncbi.nlm.nih.gov/home/about/policies/)
