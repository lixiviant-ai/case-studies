# AGENTS.md: Automated Verification and Workflow Guide (`paired-pathway-ranked-list`)

This file gives coding agents and research assistants locked denominators, offline verification commands, guardrails, and exact public Lixiviant workflow documentation links for the synthetic paired-pathway ranked-list study.

## Locked Study Scope and Denominators

- **Synthetic Scope:** 100% original synthetic tables and graphics (four 100-by-8 matrices across two panels plus 2- to 4-row joint-mapping fixtures; zero human, clinical, or GEO records). Demonstrates an information-loss limit after RNK export, never empirical prevalence, clinical validity, or tool superiority.
- **Panel 1 (Two-Row and 16-Row Signed-Sum Panel):** Gene A takes +2 in six donors and −1 in S7 and S8 (sum 10; single-row tail 20/256 = 0.078125), while Gene B takes +2 in five donors and −1 in three (sum 7; single-row tail 56/256 = 0.21875). Combined sum stays 17 (1,836 across 16 scaled copies; A/14 + B/13 = 228/182 scales by 182 to 13A + 14B = 228). Across all 56 placements (`results/placements.csv`), 20 share 0 decreases (apart: r = −0.447214, sign variance 53, tail 2/256 = 0.0078125, 8 of 8 positive), 30 share 1 (r = +0.149071, sign variance 71, tail 16/256 = 0.0625), and 6 share 2 (overlap: r = +0.745356, sign variance 89, tail 24/256 = 0.09375, 6 of 8 positive). The exact raw p-value ratio is 12-fold and half-difference floor is 11/256 (0.04296875). Both studies export byte-identical signed-row-sum `data/original.rnk` (SHA-256 `cd03fbc0f17524597ef9155d938fc2ea133317dde2c351bdbc98ddc2e5a6bd01`); the exact walk gives 25/42 and GSEApy 1.3.2 returns 0.595238 with NES 1.883126 pinned (1.868028 default).
- **Panel 2 (16 Distinct Target Profiles + 84 Background Rows):** Zero proportional pairs occur across 120 target pairs. Both studies export byte-identical 9-decimal paired-t `data/distinct.rnk` (SHA-256 `ce737ad6213e8ca4f909c05c3620bf13fd1313fe1a68b5459098959421f9f3d0`); the exact walk gives 13/14 and GSEApy 1.3.2 returns 0.928571, identical 16/16 leading-edge order at rank 22, and NES 2.390620 pinned (2.404541 default; printed nominal p-value of 0.0 is finite-draw output, not mathematical zero). Reversing S8 across all 100 rows yields 16/16 at rank 20 (walk 20/21, ES 0.952381) versus 8/16 (G00 to G07) at rank 10 (ES 0.844770). Reversing S1 instead yields 16/16 at rank 37 (walk 3/4, ES 0.750000) versus 16/16 at rank 20 (walk 20/21, ES 0.952381). Across all 256 flips under a 100-row global sharp null (`results/es_by_sign.csv`), exact absolute ES tails are 14/256 (0.0546875; 12 greater, 2 equal) versus 12/256 (0.046875; 10 greater, 2 equal), with 4 in both, 10 first-only, 8 second-only, and 234 neither. All 512 study-by-sign `prerank_rs` magnitudes match within 10^-12 (`results/engine_by_sign.csv`).
- **Local Rust Workflow Mapping Checks (`functional.paired-pathways.v1`):** Executed locally via Rust workflow and independent verifier across 8 valid cases plus 1 malformed-row intake refusal with zero hosted API jobs and zero credits spent (row L1 scaling, 256 paired signs, 5% FDR target, exclusive one-to-one mapping alternatives). Single-target results: `overlap` -> none, `apart` -> AB, `swap` -> none, `stable` -> AB. Multi-pathway results: pinned B -> AC, pinned C -> AB, joint -> neither, anchor with fixed D = +1 -> AD, malformed row -> refused before inference.

## Offline Verification Commands (Zero Network or Credentials)

Standard-library verification (Python 3.10+, zero third-party installs) plus optional Node explorer check:

```sh
python -B verify_files.py
python -B exact.py
python -B check_leading_edge.py
node check_explorer.cjs
```

Pinned package cross-checks (Python 3.11+ virtual environment with `requirements.txt` installed):

```sh
python -B check_packages.py
python -B check_leading_edge.py --packages
```

## Public Lixiviant Workflows

Before submitting custom matrices, inspect the published schema via `GET /v1/workflows/{workflow}` or `@lixiviant/mcp` (https://lixiviant.ai/docs/mcp/) and request an upfront quote (https://lixiviant.ai/docs/quotes/):

1. **`functional.paired-pathways.v1`** (5 credits): https://lixiviant.ai/docs/modules/functional/paired-pathways/ (tests pathways with FDR control on signed donor-pair matrices, 4 to 32 pairs, up to 65,000 rows, 10,000 pathways, 2,000,000 memberships, with explicit joint row-identity ambiguity blocks).
2. **`functional.preranked.launch_v2`** (5 credits): https://lixiviant.ai/docs/modules/functional/preranked/ (takes a formatted JSON request or supported handoff; rank-only permutation GSEA sharing the identical RNK-only information boundary).
3. **`functional.rotation-pathways.v1`** (5 credits): https://lixiviant.ai/docs/modules/functional/rotation-pathways/ (covariate-adjusted rotation pathway tests when the linear design and residual symmetry assumptions fit).

## Guardrails for Downstream Agents

- Never conflate raw paired-sum tails (24/256, 2/256), exploratory 100-row global-null reranked ES tails (14/256, 12/256), GSEApy gene-set permutation outputs (printed nominal p-value of 0.0 is not probability zero), or paired-workflow decision outcomes.
- Never claim `check_packages.py` tests the leading-edge, S1 reversal, or correlation claims (those are verified by `check_leading_edge.py` and `check_leading_edge.py --packages`).
- Never describe 20/56 placements as an empirical false-positive rate, never imply every shared peptide or probe follows an exclusive one-to-one mapping rather than a mixture, never present local Rust workflow checks as hosted API runs, and never claim Lixiviant recovers donor alignment from an RNK alone.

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
