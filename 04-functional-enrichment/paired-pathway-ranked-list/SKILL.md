---
name: paired-pathway-ranked-list
description: Audit whether a paired per-gene ranked list (RNK) and saved leading edge lose donor-to-gene alignment in preranked GSEA, build a compliant signed donor-table handoff, and route paired matrices with joint gene-identity ambiguity to functional.paired-pathways.v1.
---

# Skill: Auditing Paired Pathway Rankings, Leading Edges, and Donor Handoffs

Use this skill when a collaborator exports a two-column RNK ranking and leading-edge gene list from a paired study and asks whether the same donors changed together across those genes, or when preparing paired donor-effect inputs under gene-identity ambiguity.

## Step 1: Separate Per-Gene Ranking and Leading Edge from Cross-Gene Donor Alignment

Verify which evidence layer you actually possess before interpreting a preranked GSEA report:
- An RNK file holds one scalar score per gene and answers where a gene set sits in that ranking using [GSEApy `prerank`](https://gseapy.readthedocs.io/en/latest/run.html#gseapy.prerank) or [`functional.preranked.launch_v2`](https://lixiviant.ai/docs/modules/functional/preranked/) (which takes a formatted JSON request or supported handoff and shares the same RNK-only limit).
- Even saving the complete running curve and all 16 ordered leading-edge genes leaves cross-gene donor alignment unresolved, regardless of how many gene-set permutations are run.
- Run `python -B verify_files.py`, `python -B exact.py`, and `python -B check_leading_edge.py` locally (Python 3.10+ stdlib) to verify Pearson correlation (+0.745 to −0.447), sign variance (89, 71, 53), raw paired-sum tails (24/256 vs. 2/256), and S8/S1 leading-edge splits (16/16 vs. 8/16 on S8; 16/16 at rank 37 vs. rank 20 on S1).

## Step 2: Request the Aligned Signed Donor-Pair Table

Forward the verbatim handoff request from [`HANDOFF.md`](HANDOFF.md) using approved local research identifiers and transfer procedures:
- One signed effect per measured feature in each matched donor pair, using consistent pair keys and donor order across every row.
- Contrast direction, scale, preprocessing record, assignment rule, full tested universe, versioned pathway definitions, admissible identifier alternatives, and the original RNK plus scoring settings.

## Step 3: Route by Experimental Design and Assumptions

Match the statistical procedure to the actual paired design once the donor matrix is recovered:
1. **Single prespecified pathway sum under justified paired sign invariance:** Run [SciPy `permutation_test`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html) (`permutation_type="samples"`, `n_resamples=np.inf`) on the signed donor totals vector.
2. **Sample matrix with covariates or linear design:** Consider [ROAST](https://doi.org/10.1093/bioinformatics/btq401) or [`functional.rotation-pathways.v1`](https://lixiviant.ai/docs/modules/functional/rotation-pathways/) (5 credits) when the linear model and residual symmetry assumptions fit (covariates alone do not validate rotations).
3. **Full signed donor matrix, justified paired sign law, and exclusive joint ID ambiguity:** Inspect [`functional.paired-pathways.v1`](https://lixiviant.ai/docs/modules/functional/paired-pathways/) (5 credits; 4 to 32 pairs, up to 65,000 rows, 10,000 pathways, 2,000,000 memberships).

## Step 4: Inspect Contract Limits and Ambiguity Scope Before Submitting

Before uploading custom donor tables to [`functional.paired-pathways.v1`](https://lixiviant.ai/docs/modules/functional/paired-pathways/), review schema options via `GET /v1/workflows/functional.paired-pathways.v1` or `@lixiviant/mcp` (https://lixiviant.ai/docs/mcp/), check [inputs](https://lixiviant.ai/docs/inputs/) and [quotes](https://lixiviant.ai/docs/quotes/), confirm whether ambiguous rows represent mutually exclusive one-to-one assignments rather than mixtures, and verify rectangular row lengths matching `donor_ids` (malformed rows are refused before inference).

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
