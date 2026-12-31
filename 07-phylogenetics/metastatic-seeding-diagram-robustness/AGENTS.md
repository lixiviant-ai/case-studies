# AGENTS.md: Automated Verification and Workflow Guide (`metastatic-seeding-diagram-robustness`)

This guide supplies coding agents and scientific assistants with offline verification commands, locked denominators, strict evidence-layer and product boundaries, and public Lixiviant workflow links for the GSE161363 metastatic seeding diagram sensitivity study.

## Locked Study Scope & Denominators

- **Source & Cohort Hierarchy:** Quinn et al. (*Science* 2021, https://doi.org/10.1126/science.abc1944; human lung adenocarcinoma cells grown in mice; GEO GSE161363; Zenodo 4243162 CC BY 4.0 scoped strictly to that archive) plus pinned Lixiviant companion summaries at commit `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e`. Across 4 xenograft mice, 116 trees yield 106 multi-site clones, 82 within the tree-size limit (24 outside), and **74 eligible primary clones from 2 mice** (59 from the 5k mouse using 4-site `Sample2` labels LL, Liv, M, RL; 15 from the 100k mouse using 6-site `sampleID` labels LL, MS, NE, NW, SE, SW; 8 clones from 10k analyzed separately; 0 from 30k within limit). Keep 2 mice distinct from 67 clones and 788 directed site pairs.
- **Unsampled-Primary Accounting vs. Sensitivity Allowance:** In 20 of 74 primary clones, LL has no sampled tips and the published scoring convention adds one unit to the overall cost under both move limits. Keep that accounting rule distinct from the universal one-move sensitivity check (admitting histories costing at most `L* + 1`).
- **Coverage & Exclusions (926 possible pairs across 74 clones):**
  - At `L*`: 68 clones had complete direction coverage (50 with all additional features assessed + 18 with complete directed-pair coverage only; 800 pairs; 830 pairs assessed across all 74; 6 clones lacked complete direction coverage: `m100k_lg7`, `m100k_lg11`, `m100k_lg13`, `m5k_lg21`, `m5k_lg26`, `m5k_lg30`).
  - Paired `L*` and `L* + 1`: **67 clones completely assessed at both move limits** (55 from 5k, 12 from 100k; 49 with all additional features assessed + 18 with directed-pair coverage only; **788 pairs**; 825 assessed across all 74). Seven of 74 eligible clones lacked complete direction coverage at one or both limits and were excluded from paired percentages, including `m5k_lg23` (12 of 12 directions assessed at 19 moves, 8 of 12 at 20 moves; 4 unassessed). Unassessed never equals excluded.
- **Fixed Tree vs. Refined at `L*` (68 clones with complete direction coverage, `tables/fixed_vs_refined.csv`):** 21 clones with one optimal LL-anchored fixed-tree labeling (8 gained optional directions after refinement, 13 had none) vs. 47 with multiple optimal fixed-tree labelings (41 had optional directions, 6 had none; several optimal labelings can agree on every direction). Those 49 clones with optional directions held 170 of 236 required directions at `L*`.
- **Paired 67-Clone Transitions (788 pairs, `tables/transitions.csv`):**
  - 230 initially required: 127 remained required (55.2%) and 103 became optional (44.8%).
  - 229 initially optional: all 229 stayed optional (100%).
  - 329 initially excluded: 122 remained excluded (37.1%) and 207 became optional (62.9%).
  - Total optional rose from 229 to 539 (+310 = 103 + 207).
  - Clone retention (`tables/retention.csv`): 22 retained every initial requirement, 35 retained some, 10 retained none.
  - Mixed status (`tables/coexistence.csv`): 66 of 67 paired clones had an optional direction at `L* + 1` (17 of 18 clones with zero optional directions at `L*` gained at least one; sole zero-optional clone is `m100k_lg16` with 2 required directions). Of those 66, **56 also had required directions, accounting for 125 of 127 surviving requirements (98.4%)**.
- **Overlapping Paired Subsets (`tables/groups.csv`; never sum across rows):** 5k (55 clones, 546 pairs, 186 -> 108 required, 78 optional), 100k (12, 242, 44 -> 19, 25), LL sampled (47, 600, 177 -> 100, 77), LL unsampled (20, 188, 53 -> 27, 26), all additional features assessed at both limits (48, 504, 143 -> 78, 65).
- **Separate 6-Site Anatomical Sensitivity (outside the paired budget table, no general trend claim):** `m5k_lg97` shifted from 3 represented sites and 0 of 6 optional directions at `L*` = 6 to 5 represented sites and 15 of 20 optional at `L*` = 10; `m5k_lg95` shifted from 3 represented sites and 2 of 6 optional at `L*` = 5 to 5 represented sites and 0 of 20 optional at `L*` = 5.
- **Independent Two-Tree Local Check (`two_examples.py`, `source/two_trees.json`; root fixed in LL, returns to LL allowed):**
  - `m5k_lg70` (48 cells, 9 tip groups, 45 binary trees, sites LL, Liv, M, RL): marginal counts shift from 2 required, 5 optional, 5 excluded at 6 moves to 0 required, 11 optional, 1 excluded (Liv to M) at 7 moves. Fewest total changes for (LL to M, LL to RL): both = 6, M alone = 7, RL alone = 7, neither = at least 8. With at most 7 moves, both routes are individually optional yet every compatible history keeps **one or both** (histories with both remain valid at 6 and 7). On the same tree, M to RL and Liv to RL carry the same optional labels at 7 moves yet are both absent in a 6-move history.
  - Contrasting example `m5k_lg95` (28 cells, 12 tip groups, 27 binary trees, sites LL, M, RL): marginal counts shift from 2 required, 2 optional, 2 excluded at 5 moves to 2 required, 4 optional, 0 excluded at 6 moves (both LL to M and LL to RL remain required). Fewest total changes: both = 5, M alone = 7, RL alone = 7, neither = infeasible within LL, M, and RL.
- **Archived Local `phylo.migration` Verification (`tables/workflow_verification_summary.csv`):** Four local runs of version 1 of `phylo.migration` on `m5k_lg70` and `m5k_lg95` at `budget_delta` 0 and 1 matched all 36 individual direction classifications and all category counts (required, optional, excluded).

## Offline Verification Commands (No Network or API Credentials)

```sh
python -B verify_files.py
python -B check_counts.py
python -B two_examples.py
python -B verify_files.py
```

`verify_files.py` checks `SHA256SUMS.txt` and `sha256_manifest.json`, runs `check_counts.py` and `two_examples.py` to confirm zero hash drift across the 12 offline tables, verifies 4 of 4 parity in `tables/workflow_verification_summary.csv`, and checks both figure manifests (`audit == []` and input digests).

## Public Workflow Docs, Product Boundaries & Safe Agent Rules

1. **Product Boundary (`phylo.migration` vs. local joint check):** `phylo.migration` (15 credits per run; 30 credits for two billed runs on one eligible tree; https://lixiviant.ai/docs/modules/phylogenetics/migration/) classifies **individual directed site pairs** under declared assumptions. The 4-combination joint cost tables on `m5k_lg70` and `m5k_lg95` come strictly from the independent local check (`two_examples.py`). Never promise an arbitrary joint-query API feature.
2. **Input, Access-Scope & Template Rules:** `source/two_trees.json` is for offline use only and is NOT upload-ready for `phylo.migration`. Do NOT copy or recommend the older flat-caller request template from the earlier companion folder. Browsing the public catalog needs no key; inspecting `GET /v1/workflows/phylo.migration` via https://lixiviant.ai/docs/reference/ requires read access, uploading via https://lixiviant.ai/docs/inputs/ requires write access, and requesting free quotes via https://lixiviant.ai/docs/quotes/ requires submit access (also see https://lixiviant.ai/docs/mcp/). Always stop at free quotes until the account holder explicitly approves spend.
3. **Related Phylogenetics Workflows:** Route clade-support questions to `phylo.lineage.scar` (https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) and eligible multi-region bulk clone ancestry questions to `phylo.tumor.clones` (https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/). Keep patient records, individual human genetic data, and controlled-access files out of the service (https://lixiviant.ai/terms/).
4. **Statistical & Wording Guardrails for Downstream Agents:**
   - For `m5k_lg70` with at most 7 moves (root fixed in LL, returns to LL allowed), always state that LL to M and LL to RL are individually optional yet every compatible history keeps **one or both** (histories with both remain valid at 6 and 7; never claim only one can occur).
   - Never compute binomial p-values, probabilities, posteriors, credible intervals, or patient/population rates from these descriptive counts across 2 mice.
   - Never describe the four local `phylo.migration` runs (`tables/workflow_verification_summary.csv`) as hosted, quoted, or billed API calls, and never claim comparator software (FitchCount, MACHINA, MACH2, Metient, BEAM) was newly benchmarked here.
   - State "one optimal labeling on this fixed tree" rather than asserting uniqueness across refinements, and describe `m5k_lg95` as a contrasting example.

## References & Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/metastatic-seeding-diagram-robustness/
- **Lixiviant Workflow Documentation:**
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
- **Related Lixiviant Analyses & Guides:**
  - Prior route-alias audit: https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/ (pinned commit https://github.com/lixiviant-ai/case-studies/tree/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/07-phylogenetics/crispr-metastasis-route-aliases)
  - Alternative amplicon interpretations: https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
  - Endpoint reference (https://lixiviant.ai/docs/reference/), inputs (https://lixiviant.ai/docs/inputs/), quotes (https://lixiviant.ai/docs/quotes/), MCP docs (https://lixiviant.ai/docs/mcp/), pricing (https://lixiviant.ai/pricing/), billing (https://lixiviant.ai/billing-and-refunds/), terms (https://lixiviant.ai/terms/)
- **Upstream Baseline Tools & Literature (not newly benchmarked here):** Quinn et al. (2021) / FitchCount (https://doi.org/10.1126/science.abc1944), MACHINA (https://doi.org/10.1038/s41588-018-0106-z), MACH2 (https://doi.org/10.1038/s41592-026-03321-5), Metient (https://doi.org/10.1038/s41592-025-02924-8), BEAM (https://doi.org/10.1016/j.xgen.2026.101193)
- **Primary Dataset & License:** Quinn et al. (2021), GEO GSE161363 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363); Zenodo 4243162 (https://zenodo.org/records/4243162, DOI https://doi.org/10.5281/zenodo.4243162, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/, scoped strictly to Zenodo 4243162)
