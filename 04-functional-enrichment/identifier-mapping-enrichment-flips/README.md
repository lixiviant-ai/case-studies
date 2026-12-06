# Identifier Mapping Enrichment Flips — Companion Verification Package

**Dataset:** Himes et al. (2014) human airway smooth muscle RNA-seq (`GSE52778`, Bioconductor `airway`, `CC BY 4.0`)  
**Annotation:** Bioconductor 3.24 `org.Hs.eg.db` 3.24.6 (NCBI October 2026) + Reactome Release 98 (`CC BY 4.0`)  
**Lixiviant Workflow:** `functional.audit-enrichment` v2 ([API documentation](https://lixiviant.ai/docs/modules/functional/)) · [Read the article](https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/)

## Quick Reproduction (Base R Only; Optional `clusterProfiler`)

Run the standalone baseline script directly against the frozen public inputs in `inputs/`:

```bash
Rscript run_enrichment_mapping_baseline.R
```

This reproduces:
1. Standard one-sided hypergeometric + Benjamini-Hochberg (BH) over-representation analysis across all 1,564 eligible Reactome Release 98 pathways (`N = 14,001` canonical HGNC background symbols; 3,811 differentially expressed Ensembl IDs at `padj <= 0.05`, of which 21 are 1-to-many in `org.Hs.eg.db` 3.24.6, defining 3,145,728 legal one-symbol-per-feature assignments).
2. The exact comparison between A→Z first-row collapse (145 significant), Z→A last-row collapse (151 significant; 6 pathways flipping across 5% BH FDR), uncollapsed `bitr`-style mapping (3,833 symbols double-counting ambiguous features; 151 significant), and the curated 4-row canonical mapping (152 significant).
3. Direct base-R verification of `Ca2+ pathway` (`R-HSA-4086398`: A→Z 0.0594 FAIL vs. Z→A 0.0297 PASS) and `Integration of energy metabolism` (`R-HSA-163685`: fails both A→Z 0.0694 and Z→A 0.0669, yet passes at 0.0397 when the 4 priority rows are curated / 0.0391 under the full canonical mapping).
4. If `clusterProfiler` is installed, out-of-the-box `clusterProfiler::enricher()` on the same frozen gene lists (7,642 GMT-annotated background symbols; 79 vs. 82 significant; 3 pathways flipping: `R-HSA-112314`, `R-HSA-9662851`, `R-HSA-9664433`).

## Key Measured Results

| Summary (`M = 1,564` Reactome Release 98 pathways) | A→Z / Z→A Baseline | Lixiviant `functional.audit-enrichment` (3.15M mappings) |
| :--- | :--- | :--- |
| Invariant significant pathways | Mixed into single point list (145 A→Z, 151 Z→A) | **145 Included** (always ≤ 5% BH FDR) |
| Invariant non-significant pathways | Mixed into single point list | **1,412 Excluded** (always > 5% BH FDR) |
| Boundary-sensitive pathways | 6 A→Z vs. Z→A flips (misses `R-HSA-163685`) | **7 Open** (all 6 sort flips + `R-HSA-163685`) |
| After curating 4 Ensembl IDs (`PLCB1`, `CACNA1C`, `RUNX1`, `PLCG2`) | — | **152 Included · 1,412 Excluded · 0 Open** (17 ambiguous rows untouched) |

## Files Included

- `run_enrichment_mapping_baseline.R`: Standalone reproduction script (runs out of the box against `inputs/`).
- `inputs/universe.tsv`, `inputs/query.tsv`, `inputs/mapping.tsv`, `inputs/pathways.gmt`: Frozen public input files derived from GSE52778, Bioconductor 3.24 `org.Hs.eg.db` 3.24.6, and Reactome Release 98 so results reproduce identically regardless of local Bioconductor version.
- `lixiviant_request.json`: Documented public `functional.audit-enrichment` v2 request manifest matching `inputs/`.
- `pathway_comparison_summary.csv`: Complete 1,564-row table comparing A→Z, Z→A, Lixiviant audited BH ranges, and decisions (`Included`, `Open`, `Excluded`).
- `ambiguous_identifier_ledger.csv`: All 21 ambiguous differentially expressed Ensembl IDs with their A→Z choice, Z→A choice, full legal candidate symbols, impacted Open pathways, and curation priority flag.
- `figures/enrichment-sort-flip.png` & `figures/enrichment-mapping-fork.png`: Publication figures (`1600×900` dark plates).
- `DATA_PROVENANCE.md`: Complete accessions, release versions, SHA-256 digests, and licenses.
