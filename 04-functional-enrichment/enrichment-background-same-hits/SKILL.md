---
name: enrichment-background-same-hits
description: Diagnose why identical pathway hit counts flip BH significance across ORA backgrounds, clusterProfiler defaults, ambiguous gene IDs, and expression-abundance strata using offline verification scripts and Lixiviant functional workflows.
---

# Skill: Auditing ORA Background, ID Mapping, and Abundance Sensitivity

Use this skill when two over-representation analysis (ORA) reports count the same hits inside a pathway yet disagree on BH-adjusted significance, or when auditing a differential expression gene list for universe narrowing, identifier ambiguity, and abundance sensitivity.

## Step 1: Verify All Five Counts and Re-Report After Every Projection

Before comparing adjusted p-values across tools (for example, `clusterProfiler::enricher()` vs. base R `phyper`), verify all five integers and re-report them after each projection:
- N: eligible background genes (check whether `universe` was intersected with `TERM2GENE`, as under default `clusterProfiler` 4.22.1, or kept intact via `options(enrichment_force_universe = TRUE)`).
- n: selected genes inside N.
- K: eligible pathway members inside N (for R-HSA-2219528, 113 raw GMT symbols project to 74).
- k: observed selected hits inside the pathway (note that GPVI changes from 11 of 19 hits to 10 of 18 on the one-to-one subset).
- M: total pathways entering BH adjustment (check whether zero-overlap pathways with `Count == 0` were retained or dropped before BH; from an unfiltered `as.data.frame()` table, recompute via `p.adjust(p_nonzero, method = "BH", n = 1564)`).

On GSE52778 (Reactome 98, `m000111`), run `python -B verify_files.py` and `python -B reproduce.py` offline (no credentials) to confirm full (14,001 / 3,811, M = 1,564, 152 calls, PI3K/AKT 0.02788) vs. covered (7,642 / 2,285, M = 1,564, 82 calls, PI3K/AKT 0.11718).

## Step 2: Run Matched Single-Background ORA Contrasts

Use **`functional.ora_batch.launch_v2`** (1 credit, https://lixiviant.ai/docs/modules/functional/ora-batch/) to evaluate declared gene lists against pathway collections:
- Inspect the published schema via `GET /v1/workflows/functional.ora_batch.launch_v2` or `@lixiviant/mcp` (https://lixiviant.ai/mcp) and verify a free upfront quote (https://lixiviant.ai/pricing/) before submitting jobs.
- Use illustrative single-background payloads (`examples/batch_full.json`, `examples/batch_covered.json`).
- Independently check any unmodified single-background reply offline with `python -B check_batch_reply.py full reply.json` or `covered reply.json` (or test the comparator on synthetic replies via `--self-test`).

## Step 3: Separate Persistent Background Splits from Mapping-Sensitive Calls

Before curating ambiguous gene identifiers by hand, check whether the background disagreement persists across all permitted single-symbol mappings:
1. Run **`functional.audit-enrichment`** (5 credits, https://lixiviant.ai/docs/modules/functional/audit-enrichment/) on your full mapped universe, query flags, bipartite mapping table, and GMT file (`inputs/request.json`, `inputs/*.tsv`, `inputs/pathways.gmt`).
   - In a local full-background run on GSE52778 (N = 14,001), 145 pathways passed under every permitted mapping and 1,412 never passed, leaving 7 unresolved (both outcomes verified by separate exhaustive calculation across all 64 patterns / 3,145,728 legal mappings; 0 of the 70 background-lost calls ever passed on the covered background).
   - Passing unfiltered mappings against a narrowed covered universe returns a scope abstention rather than silently dropping uncovered candidates.
2. Run **`functional.curation.v1`** (5 credits, https://lixiviant.ai/docs/modules/functional/curation/) on any focal pathway to compute the minimum number of unit-cost reference choices to fix (0 fixed choices for PI3K/AKT on full background vs. 2 fixed choices for GPVI R-HSA-114604: PLCG2 together with RUNX1 or PLCB1).
3. If auditing multiple DEG thresholds simultaneously, consult **`functional.joint-enrichment.v1`** (5 credits, https://lixiviant.ai/docs/modules/functional/joint-enrichment/, reference-only and not executed in this study).

## Step 4: Test Expression-Abundance Sensitivity on One-to-One Genes

Check whether differentially expressed genes enter the selected list more often at higher abundance (15.7% to 39.3% across pooled-CPM quartiles on the 13,837 one-to-one GSE52778 genes):
- Reset the baseline strictly to the one-to-one subset (13,837 / 3,790 full yields 143 uniform calls; 7,617 / 2,281 covered yields 79 uniform calls).
- Consult **`functional.ora-robust.v2`** (5 credits, https://lixiviant.ai/docs/modules/functional/ora-robust/) and check its current request schema via `GET /v1/workflows/functional.ora-robust.v2` before uploading (see `DATA_PROVENANCE.md` for local release-code schema notes).
- Compare pathway IDs rather than totals alone (on covered one-to-one genes, 2-band 67 and 4-band 67 share only 66 IDs), check overlap between one-to-one background losses (64) and 4-band abundance losses (75, overlapping on 59 pathways), and report any multi-setting intersection (`results/shortlist_58.csv`) as exploratory with no separate 5% FDR guarantee.

## References & Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflow Documentation:**
  - `functional.ora_batch.launch_v2`: https://lixiviant.ai/docs/modules/functional/ora-batch/
  - `functional.audit-enrichment`: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.ora-robust.v2`: https://lixiviant.ai/docs/modules/functional/ora-robust/
  - `functional.curation.v1`: https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` (reference-only): https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Upstream Baseline Tools:** `clusterProfiler` 4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `DESeq2` (https://bioconductor.org/packages/DESeq2/), Reactome Release 98 (https://reactome.org/download-data), `SciPy` (https://scipy.org/), `NumPy` (https://numpy.org/)
- **Primary Dataset & License:** Himes et al. (2014), GSE52778 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/)
