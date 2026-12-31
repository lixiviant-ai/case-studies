---
name: metastatic-seeding-diagram-robustness
description: Audit which directed metastatic seeding arrows survive a one-move parsimony sensitivity check (L* to L* + 1), separate individual direction labels from joint route constraints, and prepare eligible inputs for Lixiviant phylo.migration.
---

# Skill: Auditing Metastatic Seeding Diagrams Under Alternative Histories

Use this skill when deciding which arrows belong in a metastatic seeding diagram, responding to reviewer questions on migration route ambiguity, separating unassessed directions from excluded directions, or planning paired `budget_delta` checks with Lixiviant `phylo.migration`.

## Step 1: Fix Definitions Before Inspecting Arrows

Before counting arrows or comparing move limits, declare six operational items explicitly:
1. **Input tree & clade preservation:** Record the exact tree build, tip-to-site mapping, and whether unresolved polytomies stay fixed or may resolve into clade-preserving binary trees.
2. **Primary-site and return convention:** Declare the root site (LL in GSE161363), whether returns to the primary site are allowed (allowed in this study), and any unsampled-primary accounting rule (in 20 of 74 GSE161363 primary clones, an unsampled LL adds one unit under both move limits; keep this separate from the universal +1 sensitivity test).
3. **Move cost vs. directed-pair presence:** Count every parent-to-child site change in the total move cost, and count each ordered site pair once per clone for presence-at-least-once classification.
4. **Four direction labels:** Distinguish **required** (present in every admitted history), **optional** (present in at least one admitted history and absent in another; no probability implied), **excluded** (absent from all admitted histories at the stated limit), and **unassessed** (missing coverage; never equate unassessed with excluded, as in `m5k_lg23` moving from 12 of 12 directions assessed at 19 moves to 8 of 12 at 20 moves).
5. **Summary diagram vs. single history:** Never assume the set of individually required arrows or the union of optional arrows depicts one valid complete history; two optional pairs on the same tree can have different joint answers (in `m5k_lg70` at 7 moves, LL to M and LL to RL cannot both disappear, whereas M to RL and Liv to RL can both disappear at 6 moves).
6. **Population and denominator hygiene:** Keep biological hosts (human lung adenocarcinoma cells grown in 2 mice in GSE161363) distinct from clones (67 completely assessed at both limits; 7 of 74 lacked complete direction coverage) and directed pairs (788 paired), and exclude clones lacking complete coverage from paired percentages.

## Step 2: Reproduce the GSE161363 Sensitivity Audit Offline

Run the zero-credential standard-library verifier and table builders from this companion directory:

```sh
python -B verify_files.py
python -B check_counts.py
python -B two_examples.py
python -B verify_files.py
```

Verify the key outputs:
- Paired 67 clones (788 pairs): 127 of 230 required directions held (55.2%) and 103 became optional; 122 of 329 excluded directions held (37.1%) and 207 became optional; all 229 initially optional stayed optional.
- Coexistence: 66 of 67 paired clones had an optional direction at `L* + 1`, and 56 of those 66 also had a required direction, accounting for 125 of 127 surviving requirements (98.4%; only `m100k_lg16` had 0 optional directions).
- Independent two-tree joint check (`two_examples.py` on `source/two_trees.json`; root fixed in LL, returns to LL allowed): fewest total changes on `m5k_lg70` are 6 (both), 7 (LL to M alone), 7 (LL to RL alone), and at least 8 (neither), so every compatible history with at most 7 moves keeps **one or both**; contrasting clone `m5k_lg95` gives 5, 7, 7, and infeasible within LL, M, and RL. Four local runs of version 1 of `phylo.migration` matched all 36 individual direction classifications and category counts (`tables/workflow_verification_summary.csv`).

## Step 3: Route Eligible Preclinical Inputs to Lixiviant Workflows

Match the analytical question to the documented workflow before requesting a quote:
- **Individual directed migration routes at `L*` vs. `L* + 1`:** Use **`phylo.migration`** (15 credits per run; 30 credits for two billed runs on one eligible tree; https://lixiviant.ai/docs/modules/phylogenetics/migration/). Documented Newick-mode limits are 8 MiB for raw Newick-plus-organ JSON, up to 5,000 raw cells contracted to at most 128 monochrome clades, and 2 to 12 sites; use one upload role (`source` or `request`) per request as documented at https://lixiviant.ai/docs/inputs/. Remember `phylo.migration` classifies individual directed site pairs; it does not promise arbitrary joint multi-arrow queries, and `source/two_trees.json` is for offline checks only (not upload-ready).
- **Support for clades in the underlying lineage tree:** Use **`phylo.lineage.scar`** (https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) before treating any grouping as fixed.
- **Bulk multi-region tumor clone ancestry (VAF/CNA):** Use **`phylo.tumor.clones`** (https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/), recognizing that clone ancestry alone does not determine anatomical transit routes.
- **Data eligibility:** Research use only; keep patient records, individual human genetic data, and controlled-access files out of the service (https://lixiviant.ai/terms/).

## Step 4: Inspect Schema and Request Free Quotes Safely

Before starting any paid run on custom eligible data:
1. Inspect the public workflow catalog (no key needed) and `GET /v1/workflows/phylo.migration` via https://lixiviant.ai/docs/reference/ (read access) or `@lixiviant/mcp` (https://lixiviant.ai/docs/mcp/) without uploading local files.
2. Once the account holder approves an exact eligible input file and primary-site convention, upload via https://lixiviant.ai/docs/inputs/ (write access) and request two separate free quotes (`budget_delta` 0 and 1, keeping all other parameters fixed; https://lixiviant.ai/docs/quotes/ requires submit access; see https://lixiviant.ai/pricing/ and https://lixiviant.ai/billing-and-refunds/), stopping for explicit approval before starting paid work.
3. After an authorized pair of runs, join by clone, site map, origin, and destination, verify complete coverage before reporting percentages, and separate required, optional, excluded, and unassessed directions cleanly in figure legends and Methods text.

## References & Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/metastatic-seeding-diagram-robustness/
- **Lixiviant Workflow Documentation:**
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
- **Related Lixiviant Analyses & Guides:**
  - Prior route-alias audit: https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/ (pinned commit https://github.com/lixiviant-ai/case-studies/tree/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/07-phylogenetics/crispr-metastasis-route-aliases)
  - Alternative amplicon interpretations: https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
  - Endpoint reference (https://lixiviant.ai/docs/reference/), inputs (https://lixiviant.ai/docs/inputs/), quotes (https://lixiviant.ai/docs/quotes/), quickstart (https://lixiviant.ai/docs/quickstart/), MCP docs (https://lixiviant.ai/docs/mcp/), pricing (https://lixiviant.ai/pricing/), billing (https://lixiviant.ai/billing-and-refunds/), terms (https://lixiviant.ai/terms/)
- **Upstream Baseline Methods (not newly benchmarked here):** Quinn et al. (2021) / FitchCount (https://doi.org/10.1126/science.abc1944), MACHINA (https://doi.org/10.1038/s41588-018-0106-z), MACH2 (https://doi.org/10.1038/s41592-026-03321-5), Metient (https://doi.org/10.1038/s41592-025-02924-8), BEAM (https://doi.org/10.1016/j.xgen.2026.101193)
- **Primary Dataset & License:** Quinn et al. (2021), GEO GSE161363 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363); Zenodo 4243162 (https://zenodo.org/records/4243162, DOI https://doi.org/10.5281/zenodo.4243162, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/, scoped strictly to Zenodo 4243162)
