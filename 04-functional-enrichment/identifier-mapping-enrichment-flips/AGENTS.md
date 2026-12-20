# Agent Navigation & Verification Contract

This folder is the sanitized public companion package for:
`https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/`

## Fast Verification Command

Run this first to verify all four frozen input SHA-256 digests and independently recompute every reported BH, BY, non-local rank-coupling, 4-row curation, and `clusterProfiler`-equivalent count using only the Python 3 standard library:

```bash
python verify_mapping_flips.py inputs
```

Expected exit code: `0` (~0.4 seconds), ending with `ALL ASSERTIONS PASSED`.

Optional base-R verification (plus `clusterProfiler::enricher()` if installed):

```bash
Rscript run_enrichment_mapping_baseline.R inputs
```

## Public Lixiviant Workflows Covered

1. `functional.audit-enrichment` v2 — Full-family BH enrichment audit across all permitted one-symbol-per-feature mappings of ambiguous source identifiers (`https://lixiviant.ai/docs/modules/functional/audit-enrichment/`).
2. `functional.curation.v1` v1 — Exact minimum-cost reference pinning (`bijection` model) protecting focal pathway decisions across BH and joint BH+BY levels (`https://lixiviant.ai/docs/modules/functional/curation/`).
3. `functional.joint-enrichment.v1` v1 — Joint BH robustness frontiers across lossless mapping blocks (`frontier`) and descriptive simultaneous lower discovery counts (`simultaneous`) (`https://lixiviant.ai/docs/modules/functional/joint-enrichment/`).

## Scope Boundaries

- Primary comparisons hold the fixed background (`N = 14,001` HGNC symbols), selected DEG set (`3,811` Ensembl IDs at `padj <= 0.05`, `21` ambiguous, `0` candidate collisions, `3,145,728` legal assignments = `64` lossless pathway-distinct worlds), and frozen Reactome Release 98 catalogue (`M = 1,564` pathways of size 10–500) identical across baselines and Lixiviant workflows.
- On `M = 1,564`, `functional.audit-enrichment` runs with `compute_curation_minimum: false` (delegating exact minimum curation sets to `functional.curation.v1`), and `functional.joint-enrichment.v1` is used for BH frontiers and descriptive-only `simultaneous` lower counts (`alpha = 0.05`, `tail_le = 1e-4`), while BY protection is computed with `functional.curation.v1` and checked directly by `verify_mapping_flips.py`.
- Live Reactome Release 99 (`M = 1,573`, checked 2026-12-20) preserves all 6 A→Z/Z→A BH flips, the hidden 7th flip `R-HSA-163685`, and the `8/32` non-local BH coupling on `R-HSA-114604`; `inputs/pathways.gmt` stays frozen at Release 98 for deterministic reproduction.
- All inputs and results are strictly public and openly licensed (`CC BY 4.0` / `Artistic-2.0`). Do not infer undocumented API parameters or internal implementation details from this folder.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
- **Lixiviant Workflows:**
  - `functional.audit-enrichment` v2: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.curation.v1` v1: https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` v1: https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Upstream Baseline Tools:** `org.Hs.eg.db` v3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `AnnotationDbi` v1.76.1 (https://bioconductor.org/packages/AnnotationDbi/), `DESeq2` v1.54.2 (https://bioconductor.org/packages/DESeq2/), `clusterProfiler` v4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `airway` v1.34.0 (https://bioconductor.org/packages/airway/), Reactome Human Pathways Release 98 & 99 (https://reactome.org/)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); Reactome Knowledgebase (DOI https://doi.org/10.1093/nar/gkad1025 & https://doi.org/10.1093/nar/gkaf1223, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); `org.Hs.eg.db` (`Artistic-2.0` https://opensource.org/license/artistic-2-0)
