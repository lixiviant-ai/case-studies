# What GSEApy cannot recover from a ranked list

Reproducible companion repository for [What GSEApy cannot recover from a ranked list](https://lixiviant.ai/analyses/paired-pathway-ranked-list/).

Every matrix in this folder is 100% synthetic (four 100-by-8 matrices across two panels, two studies per panel, one shared RNK per panel, zero human or clinical records). In the first panel (`original.rnk`, signed row sums), shifting donor overlap changes across-donor Pearson correlation from +0.745 to −0.447 and raw paired-sum tails 12-fold (24/256 vs. 2/256) while GSEApy receives identical rankings. In the second panel (`distinct.rnk`, paired t-statistics rounded to nine decimals), both studies share all 16 leading-edge genes in identical order at rank 22, yet reversing donor S8 keeps 16/16 targets in the leading edge in one study versus 8/16 (G00 to G07) in the other.

To test all 56 placements offline in a browser with zero network calls, download raw [`explore.html`](https://raw.githubusercontent.com/lixiviant-ai/case-studies/main/04-functional-enrichment/paired-pathway-ranked-list/explore.html) and open it locally: choose S6, S7, S8 and then S1, S2, S3, and watch S8 and the total of 17. See [`HANDOFF.md`](HANDOFF.md) for the copyable donor-table request.

![Two panels on synthetic eight-donor gene effects. Left: with fixed gene totals of 10 and 7, six of eight donor sums are positive when two decreases overlap, versus all eight when none overlap. Right: raw paired-sum p-values across 56 placements drop from 24/256 to 2/256 while GSEApy receives the same ranking.](figures/paired-pathway-donors-hero.png)

## Verify locally

All core checks run offline with zero network access, accounts, or credentials. Standard-library scripts require **Python 3.10+**, while pinned package cross-checks use **Python 3.11+** (tested on CPython 3.12.16 and 3.13.5) with `requirements.txt` (`numpy==2.3.5`, `pandas==2.2.3`, `scipy==1.17.0`, `gseapy==1.3.2`).

1. **Standard-library verification (Python 3.10+, zero third-party installs):**
   ```sh
   python -B verify_files.py
   python -B exact.py
   python -B check_leading_edge.py
   ```
   `verify_files.py` checks all 35 companion SHA-256 digests against `SHA256SUMS.txt`. `exact.py` verifies all 56 placements (`results/placements.csv`), both shared RNK digests (`original.rnk` `cd03fbc0f17524597ef9155d938fc2ea133317dde2c351bdbc98ddc2e5a6bd01`, `distinct.rnk` `ce737ad6213e8ca4f909c05c3620bf13fd1313fe1a68b5459098959421f9f3d0`), exact walks 25/42 and 13/14, and all 256 sign flips at 6, 9, and 12 decimal places. `check_leading_edge.py` independently verifies correlations, sign variances (89, 71, 53), observed leading-edge order, S8 and S1 reversals, and all 512 nine-decimal walks directly from `data/`.

2. **Optional offline explorer logic check (Node.js):**
   ```sh
   node check_explorer.cjs
   ```
   Checks all 56 placement options, three presets, total 17, probabilities, and 256-tile counts in `explore.html`.

3. **Pinned package cross-checks (Python 3.11+, virtual environment outside this folder):**
   ```sh
   python -m venv ../paired-env
   ../paired-env/bin/python -m pip install -r requirements.txt
   ../paired-env/bin/python -B check_packages.py
   ../paired-env/bin/python -B check_leading_edge.py --packages
   ```
   On Windows use `..\paired-env\Scripts\python.exe`. `check_packages.py` regenerates both distinct matrices (`build_distinct.py`), confirms 114 SciPy sum tests and 51,200 paired t-statistics, runs four GSEApy 1.3.2 `prerank` checks (`results/gseapy.csv`), and verifies all 512 `prerank_rs` magnitudes within 10^-12 (`results/engine_by_sign.csv`). `check_leading_edge.py --packages` additionally checks both pinned and upstream default GSEApy settings and verifies all six positive peaks, rank positions, `Tag %` counts, and ordered `Lead_genes` lists.

To redraw both dark-plate figures from `data/` and `results/` (Matplotlib 3.10+ and Inter plus Source Serif 4 fonts via `LIXIVIANT_FONT_DIR`), run `python -B render_figures.py` and see [`figures/README.md`](figures/README.md).

![Two panels on 16 distinct synthetic target genes in a 100-gene ranking. Top: both studies peak at rank 22 (ES 13/14); reversing donor S8 shifts peaks to rank 20 (0.9524) with shared decreases and rank 10 (0.8448) without them. Bottom: 256 global-null flips yield 14/256 versus 12/256 absolute ES tails.](figures/paired-pathway-rerank-square.png)

## Two-Gene Correlation, Sign Variance, and Hand Count

Let h be the number of donors where both A (two decreases, S7 and S8; sum 10) and B (three decreases; sum 7) decrease. Across all 56 placements (alternative constructed datasets, not an empirical false-positive rate), the Pearson correlation is (8h − 6)/sqrt(180). Under independent fair signs, writing c_i = A_i + B_i gives sign variance sum(c_i^2) = 49 + 2 * sum(A_i B_i), where the cross-product sums to 20, 11, or 2 across overlaps.

| Shared decreases (h) | Placements (of 56) | Pearson r | Sign variance | Inclusive absolute tail |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 6 | +0.745356 | 89 | 24/256 (0.09375) |
| 1 | 30 | +0.149071 | 71 | 16/256 (0.0625) |
| 0 | 20 | −0.447214 | 53 | 2/256 (0.0078125) |

With two shared decreases, donor magnitudes are 4, 4, 4, 4, 4, 1, 2, 2 (sum 25). Flipping any subset of weight w leaves 25 − 2w, which stays at least 17 when w <= 4: 1 empty subset + 1 choice of the 1 + 2 choices of a single 2 + 2 choices of 1 with a 2 + 1 choice of both 2s + 5 choices of any single 4 = 12 positive patterns, plus 12 full reversals = 24 of 256. Any single scalar rule reading only the shared ranking must miss at least one extreme study's raw p-value by at least half their gap (11/256 = 0.04296875).

Dividing A and B by their L1 norms gives A/14 + B/13 (sum 228/182), which scales by 182 to 13A + 14B (sum 228). Positive scaling preserves sign-flip counts; agreement with the unnormalized 2/16/24 counts across all 56 placements is an extra checked result of this construction rather than a general normalization rule. For one prespecified pathway sum under independent fair signs, SciPy reproduces both raw tails directly:

```python
import numpy as np
from scipy import stats

for totals in ([4, 4, 4, 4, 4, 1, -2, -2], [1, 1, 1, 4, 4, 4, 1, 1]):
    out = stats.permutation_test(
        (np.asarray(totals),), np.sum,
        permutation_type="samples", n_resamples=np.inf, alternative="two-sided",
    )
    print(len(out.null_distribution), out.pvalue)
```

Expected output is 256 and 0.09375, then 256 and 0.0078125.

## Leading Edge, S8/S1 Reversals, and GSEApy Settings

In Panel 2 (16 distinct non-proportional target profiles G00 to G15 plus 84 varying background rows G16 to G99), all 100 rows are ranked by paired t-statistics rounded to nine decimals before sorting and weighting. S8 and S1 are selected illustrations from the full 256-assignment enumeration; reversing a donor keeps that donor in the matrix.

| Assignment (distinct panel) | Two shared decreases | No shared decreases |
| :--- | :--- | :--- |
| Observed | 16/16 through rank 22, walk 13/14 (0.928571) | Same 16 in same order through rank 22, walk 13/14 |
| Reverse S8 across all 100 rows | 16/16 through rank 20, walk 20/21 (0.952381) | 8/16 (G00 to G07) through rank 10, ES 0.844770 |
| Reverse S1 instead | 16/16 through rank 37, walk 3/4 (0.750000) | 16/16 through rank 20, walk 20/21 (0.952381) |

Under a 100-row global sharp null across all 256 column flips (`results/es_by_sign.csv`), absolute ES exceeds 13/14 in 12 versus 10 patterns and equals 13/14 in 2 versus 2 patterns, giving inclusive tails of 14/256 (0.0546875) versus 12/256 (0.046875). Four assignments enter both tails, 10 enter only the first, 8 enter only the second, and 234 enter neither (coupled comparisons, not 18 independent observations; straddling 0.05 is no test of a difference between studies).

| Panel (GSEApy 1.3.2 `prerank`, TARGET) | Exact walk ES | Pinned NES (10k, seed 731) | Default NES (1k, seed 123) | Pinned nominal p | Default nominal p |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Panel 1: Signed row sums (`original.rnk`) | 25/42 (0.595238) | 1.883126 | 1.868028 | 0.00484496 | 0.0 |
| Panel 2: Paired t-scores (`distinct.rnk`) | 13/14 (0.928571) | 2.390620 | 2.404541 | 0.0 | 0.0 |

Printed nominal p-values of 0.0 are finite gene-set simulation outputs and never establish mathematical probability zero.

## Local Pathway Ambiguity Controls (Separate Layer)

The canonical article's ambiguity section reports results from a local Rust workflow and independent verifier for [`functional.paired-pathways.v1`](https://lixiviant.ai/docs/modules/functional/paired-pathways/) across eight valid synthetic cases and one separate malformed input check (zero hosted API jobs, zero credits spent). The public Python scripts in this folder contain the two ranking demonstrations and do not replay that workflow. Each row is divided by its sum of absolute effects; the workflow evaluates the pathways across all 256 common sign assignments at a 5% false discovery rate target, and a pathway name must retain support across every admitted one-to-one mapping (this example imposes exclusive one-to-one assignments and does not model mixtures).

| Input and candidate pathway family | Local workflow outcome |
| :--- | :--- |
| A and fixed B with two shared decreases, testing AB | No name retained |
| A and fixed B with no shared decreases, testing AB | AB |
| A with either row eligible for B, testing AB | No name retained |
| Both candidate rows have no shared decreases (S1 to S3 and S2 to S4), testing AB | AB |
| Overlapping row fixed to B, other row to C, testing AB and AC | AC |
| Overlapping row fixed to C, other row to B, testing AB and AC | AB |
| Both assignments admitted jointly, testing AB and AC | No name retained |
| Both assignments plus fixed row D = +1 in all 8 pairs, testing AB, AC, and AD | AD |
| Malformed row with wrong donor length | Input refused before inference |

## Repository Inventory

| Path | Rows / Scope | Role |
| :--- | :--- | :--- |
| `data/original_overlap.tsv`, `data/original_apart.tsv` | 100 data rows each | Panel 1 synthetic matrices (16 scaled target rows, 84 constant background rows) |
| `data/original.rnk`, `data/original.gmt` | 100 rows; 2 gene sets | Shared Panel 1 signed row-sum ranking and TARGET (16) / REFERENCE (20) sets |
| `data/distinct_overlap.tsv`, `data/distinct_apart.tsv` | 100 data rows each | Panel 2 synthetic matrices (16 distinct non-proportional targets, 84 varying rows) |
| `data/distinct.rnk`, `data/distinct.gmt` | 100 rows; 2 gene sets | Shared Panel 2 paired t-score ranking (9 dp) and TARGET (16) / REFERENCE (20) sets |
| `results/placements.csv` | 56 data rows | Exact raw and row-L1 normalized paired-sum tails across all 56 placements |
| `results/gseapy.csv` | 8 data rows | Pinned GSEApy 1.3.2 `prerank` ES, NES, and printed nominal p-values |
| `results/es_by_sign.csv` | 256 data rows | Exact signed ES fractions and inclusive `|ES| >= 13/14` flags across 256 flips |
| `results/engine_by_sign.csv` | 512 data rows | Cross-check of GSEApy `prerank_rs` absolute ES vs. exact integer walk (within 10^-12) |
| `exact.py`, `check_leading_edge.py`, `check_packages.py`, `build_distinct.py`, `verify_files.py` | Offline Python scripts | Zero-dependency verifiers, leading-edge/S1 check, pinned package audit, matrix builder, SHA-256 check |
| `explore.html`, `check_explorer.cjs` | Offline HTML + Node test | Zero-network 56-placement explorer (strict `default-src 'none'` CSP) and logic test |
| `HANDOFF.md`, `requirements.txt` | Handoff + pins | Copyable donor-table handoff checklist and pinned Python package versions |
| `render_figures.py`, `figures/` | Dark-plate renderer + assets | Figure builder, `lixfig.py`, PNG/SVG/JSON manifests, captions, and alt-text |
| `SHA256SUMS.txt`, `sha256_manifest.json` | Integrity manifests | Complete SHA-256 checksums for all 35 companion files verified by `verify_files.py` |

## License

All scripts, original synthetic tables, companion documentation, and rendered dark-plate graphics in this directory are licensed under the [MIT License](https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-pathway-ranked-list/
- **Lixiviant Workflows:**
  - `functional.paired-pathways.v1` (5 credits): https://lixiviant.ai/docs/modules/functional/paired-pathways/
  - `functional.preranked.launch_v2` (5 credits, rank-only reference): https://lixiviant.ai/docs/modules/functional/preranked/
  - `functional.rotation-pathways.v1` (5 credits, covariate-adjusted rotation reference): https://lixiviant.ai/docs/modules/functional/rotation-pathways/
- **Platform Guides & Policies:** Inputs (https://lixiviant.ai/docs/inputs/), Quotes (https://lixiviant.ai/docs/quotes/), Results (https://lixiviant.ai/docs/results/), MCP (https://lixiviant.ai/docs/mcp/), Privacy (https://lixiviant.ai/privacy/), Terms (https://lixiviant.ai/terms/)
- **Upstream Baseline Tools & Methods:**
  - GSEApy 1.3.2: https://gseapy.readthedocs.io/en/latest/run.html#gseapy.prerank (DOI https://doi.org/10.1093/bioinformatics/btac757)
  - Broad GSEA FAQ #7 & User Guide: https://docs.gsea-msigdb.org/GSEA/GSEA_FAQ/#7-can-i-use-gsea-to-analyze-paired-samples (DOI https://doi.org/10.1073/pnas.0506580102) and https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/
  - SciPy 1.17.0 (`permutation_test`): https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html (DOI https://doi.org/10.1038/s41592-019-0686-2)
  - NumPy 2.3.5 (https://numpy.org/) and pandas 2.2.3 (https://pandas.pydata.org/)
  - Winkler et al. 2014 (sign-flipping): https://doi.org/10.1016/j.neuroimage.2014.01.060
  - Wu et al. 2010 (ROAST): https://doi.org/10.1093/bioinformatics/btq401
- **Primary Dataset & License:** 100% synthetic constructed 8-donor tables and rendered graphics (zero human or clinical records), licensed under the MIT License (https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE)
