# AGENTS.md: Automated Verification and Workflow Guide (`enrichment-background-same-hits`)

This file gives coding agents and scientific assistants verifiable offline commands, locked denominators, evidence-layer boundaries, and public Lixiviant workflow documentation links for the GSE52778 Reactome 98 over-representation background and abundance study.

## Locked Study Scope & Denominators

- **Dataset:** Himes et al. (2014) human airway smooth muscle dexamethasone RNA-seq (GSE52778, 8 paired libraries across 4 donor cell lines: SRR1039508, SRR1039509, SRR1039512, SRR1039513, SRR1039516, SRR1039517, SRR1039520, SRR1039521), Reactome Release 98 (1,564 pathways, size 10 to 500 after universe projection), Bioconductor 3.24 org.Hs.eg.db 3.24.6.
- **Mapping & Background Sweep:** 13,919 mapped Ensembl features yield 14,001 distinct candidate symbols (3,811 selected under reference mapping `m000111`) vs. 7,642 pathway-covered symbols (2,285 selected; 6,359 removed symbols outside this retained Reactome 98 collection, 1,526 selected or 24.0%). Twenty-one ambiguous selected Ensembl IDs define 3,145,728 legal single-symbol assignments collapsing to 64 pathway-distinct binary patterns.
  - Focal term R-HSA-2219528 (PI3K/AKT Signaling in Cancer; a Reactome label on airway smooth muscle cells establishing neither cancer biology nor pathway activation): 113 raw GMT symbols projected to 74 eligible members, 32 hits; BH 0.02788 (full, 152 calls) vs. 0.11718 (covered, 82 calls; 70 lost, 0 gained).
  - None of the 70 lost pathways ever passed on the covered background in any of the 64 patterns: 79 pass both always, 63 pass full-only always (incl. PI3K/AKT, 0 unit-cost fixed reference choices on full background), 7 depend on mapping in full only (incl. GPVI R-HSA-114604, 11 of 19 hits, raw p = 0.00470553; rank 147 to 148 when `ENSG00000159216` flips to RUNX1 and R-HSA-8934593 moves 10 to 11 of 18 hits; 2 unit-cost fixed choices: PLCG2 with RUNX1 or PLCB1), 3 depend on mapping in covered only, 1,412 miss both always.
  - Versioned R 4.6.2 / clusterProfiler 4.22.1 comparison (`run_r_baselines.R`, `results/r_session_info.txt`): default `enrichment_force_universe = FALSE` yields N = 7,642, M = 1,552, BH = 0.11628, 82 calls; opt-in `options(enrichment_force_universe = TRUE)` yields N = 14,001, M = 1,552, BH = 0.02767, 154 calls (+2 zero-overlap family flips: R-HSA-2032785, R-HSA-5669034).
- **Abundance Sensitivity (Distinct One-to-One Denominator):** 13,837 one-to-one eligible genes (3,790 selected; pooled-CPM quartile selection rates 15.7%, 24.6%, 30.0%, 39.3%) and 7,617 covered one-to-one genes (2,281 selected). Never compare 152 directly to 69; compare against matched uniform one-to-one baselines (143 full, 79 covered). Note that GPVI changes from 11 of 19 hits to 10 of 18 on the one-to-one subset.
  - Full one-to-one: 143 (uniform) to 75 (2 bands), 69 (4 bands: 68 retained, 75 lost with 59 overlapping the 64 one-to-one background losses, 1 gained: TNFs R-HSA-5669034), 67 (8 bands).
  - Covered one-to-one: 79 (uniform) to 67 (2 bands), 67 (4 bands; shares 66 IDs with 2-band, dropping R-HSA-9820460 and adding R-HSA-1483206), 60 (8 bands).
  - Synthetic 100-gene control (40/50 + 10/50, 16/20 pathway hits): uniform p = 0.00252 vs. exact conditional probability 13,522,236/20,963,833 (approximately 0.64502689).
  - Exploratory shortlist: 58 pathways (`results/shortlist_58.csv`, all 136 settings, including stable example Extracellular matrix organization R-HSA-1474244; no separate 5% FDR guarantee; pooled-CPM conditioning uses the same 8 libraries so lost calls are not established as false positives).

## Offline Verification Commands (No Network or API Credentials)

```sh
python -B verify_files.py
python -B reproduce.py
python -B check_batch_reply.py --self-test
python -B crosscheck.py
```

Note that `check_batch_reply.py --self-test` tests the comparator on synthetic replies. Optional versioned R comparison (requires R 4.6+ with `clusterProfiler` and `jsonlite`):

```sh
Rscript run_r_baselines.R . results
```

## Public Workflow Docs vs. Archived Local Checks

Keep the four evidence layers separate when reporting results: offline Python reference calculations, the versioned R comparison, the archived local release-code checks (`results/workflow_verification_summary.csv`: 17 completed/partial local checks + 1 covered-background abstention = 18 local executions, plus 1 separate deliberate `upload.v1` refusal check; technical option notes are in `DATA_PROVENANCE.md`), and public self-service workflows. Before submitting custom files to any deployed endpoint, inspect the published schema via `GET /v1/workflows/{workflow}` or `@lixiviant/mcp` (https://lixiviant.ai/mcp) and review a free upfront quote (https://lixiviant.ai/pricing/):

1. **`functional.ora_batch.launch_v2`** (1 credit): https://lixiviant.ai/docs/modules/functional/ora-batch/
   - Illustrative single-background payloads: `examples/batch_full.json` and `examples/batch_covered.json` (checked locally via `check_batch_reply.py`).
2. **`functional.audit-enrichment`** (5 credits): https://lixiviant.ai/docs/modules/functional/audit-enrichment/
   - Local full-background run (N = 14,001) settled 145 always-pass and 1,412 never-pass pathways and left 7 unresolved (both outcomes verified offline); raw unfiltered covered inputs returned a scope abstention.
3. **`functional.curation.v1`** (5 credits): https://lixiviant.ai/docs/modules/functional/curation/
   - Local unit-cost pinning check from `m000111`: 0 fixed reference choices for PI3K/AKT on full background vs. 2 fixed choices (PLCG2 with RUNX1, tying PLCG2 with PLCB1) for GPVI.
4. **`functional.ora-robust.v2`** (5 credits): https://lixiviant.ai/docs/modules/functional/ora-robust/
   - Local stratified checks matched all 1,564 settled decisions across all 6 airway band runs and settled non-reject on the 100-gene synthetic control.
5. **`functional.joint-enrichment.v1`** (5 credits, reference-only, not executed in this study): https://lixiviant.ai/docs/modules/functional/joint-enrichment/

## Guardrails for Downstream Agents

- Keep full-background (14,001 / 3,811), covered-background (7,642 / 2,285), and one-to-one (13,837 / 3,790 and 7,617 / 2,281) denominators strictly separated, and re-report N, n, K, k, and M after every projection.
- Do not add one-to-one background losses (64) and 4-band abundance losses (75) without noting their 59-pathway overlap.
- Do not treat `shortlist_58.csv` as having a separate 5% FDR guarantee, do not describe R-HSA-1474244 as a validated biological control (it is a stable example among the 58), and do not describe local release-code checks as deployed HTTP service jobs.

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
