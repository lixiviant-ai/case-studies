---
name: audit-identifier-mapping-enrichment-flips
description: Verify row-order sensitivity in Ensembl-to-HGNC pathway over-representation analysis, detect hidden dual-sort misses and cross-pathway BH rank coupling, and compute exact minimum curation sets using Lixiviant functional enrichment workflows.
---

# Auditing Identifier-Mapping Flips in Pathway Enrichment

Use this skill when an RNA-seq or proteomics pipeline maps Ensembl or UniProt identifiers to HGNC gene symbols (`AnnotationDbi::select`, `mapIds`, `dplyr::distinct`, or `clusterProfiler::bitr`) before running Reactome or GO over-representation analysis, and you want to verify whether 5% BH or BY pathway calls survive all legal 1-to-many assignments.

## Step 1 — Run the Offline Verifier

```bash
python verify_mapping_flips.py inputs
```

Confirm exit code `0` and `ALL ASSERTIONS PASSED` before citing any count from `pathway_comparison_summary.csv`, `ambiguous_identifier_ledger.csv`, or `results/*.csv`.

## Step 2 — Audit Your Own Mapping Table

1. **Preserve every legal 1-to-many candidate row:** Export `universe.tsv`, `query.tsv`, `mapping.tsv` (without collapsing 1-to-many rows by alphabetical sort or passing uncollapsed duplicates into `enricher()`), and your full `pathways.gmt`.
2. **Screen the full pathway family:** Run `functional.audit-enrichment` (`https://lixiviant.ai/docs/modules/functional/audit-enrichment/`, `audit_scope: "full_family"`, `compute_curation_minimum: false`) to separate mapping-invariant Included and Excluded pathways from Open boundary calls—catching pathways such as `R-HSA-163685` that fail both A→Z and Z→A sorts yet pass once canonical symbols are retained.
3. **Compute exact minimum-cost curation (including non-local BH coupling and BY protection):** Run `functional.curation.v1` (`https://lixiviant.ai/docs/modules/functional/curation/`, `model: "bijection"`) on each Open or focal pathway across BH and BY levels. Do not assume pinning only in-pathway ambiguous genes stabilizes a BH call: on `R-HSA-114604`, pinning its sole ambiguous member `PLCG2` still fails 8/32 worlds until an off-pathway gene (`RUNX1` or `PLCB1`) is also pinned.
4. **Resolve remaining boundary controls and joint frontiers:** Run `functional.joint-enrichment.v1` (`https://lixiviant.ai/docs/modules/functional/joint-enrichment/`, `goal: "frontier"` for BH boundaries and `goal: "simultaneous"` for descriptive lower discovery counts) to settle conservative screen controls and verify reversal costs across the full mapping space.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
- **Lixiviant Workflows:**
  - `functional.audit-enrichment` v2: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.curation.v1` v1: https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` v1: https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Upstream Baseline Tools:** `org.Hs.eg.db` v3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `AnnotationDbi` v1.76.1 (https://bioconductor.org/packages/AnnotationDbi/), `DESeq2` v1.54.2 (https://bioconductor.org/packages/DESeq2/), `clusterProfiler` v4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `airway` v1.34.0 (https://bioconductor.org/packages/airway/), Reactome Human Pathways Release 98 & 99 (https://reactome.org/)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); Reactome Knowledgebase (DOI https://doi.org/10.1093/nar/gkad1025 & https://doi.org/10.1093/nar/gkaf1223, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); `org.Hs.eg.db` (`Artistic-2.0` https://opensource.org/license/artistic-2-0)
