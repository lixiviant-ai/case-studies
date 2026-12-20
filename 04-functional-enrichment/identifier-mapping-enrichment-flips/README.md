# Identifier Mapping Enrichment Flips — Companion Verification Package

**Dataset:** Himes et al. (2014) human airway smooth muscle RNA-seq (`GSE52778`, Bioconductor `airway` 1.34.0, `CC BY 4.0`)  
**Annotation:** Bioconductor 3.24 `org.Hs.eg.db` 3.24.6 (NCBI October 2026, `Artistic-2.0`) + frozen Reactome Release 98 (`CC BY 4.0`; live Release 99 equivalence verified 2026-12-20)  
**Lixiviant Workflows:** [`functional.audit-enrichment`](https://lixiviant.ai/docs/modules/functional/audit-enrichment/) v2 · [`functional.curation.v1`](https://lixiviant.ai/docs/modules/functional/curation/) v1 · [`functional.joint-enrichment.v1`](https://lixiviant.ai/docs/modules/functional/joint-enrichment/) v1 · [Read the canonical analysis](https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/)

## Quick Verification (< 1 s, Python 3 Standard Library Only)

Run the standalone zero-Lixiviant verifier directly against the frozen public inputs in `inputs/`:

```bash
python verify_mapping_flips.py inputs
```

This checks all four input SHA-256 digests and independently recomputes in ~0.4 seconds (exit code `0`, zero external dependencies):
1. Candidate-collision check across all 3,811 differentially expressed Ensembl IDs (`padj <= 0.05`; 21 ambiguous, 0.55%; 0 collisions; 3,145,728 legal one-symbol-per-feature assignments partitioning losslessly into 64 pathway-distinct worlds).
2. Standard one-sided hypergeometric + BH 5% over-representation analysis across all 1,564 Reactome Release 98 pathways (`N = 14,001`): A→Z first-row collapse (145 significant), Z→A last-row collapse (151 significant; 6 flips), uncollapsed `bitr`-style mapping (`|S| = 3,833`; 151 significant), canonical mapping (152 significant; hidden 7th flip `R-HSA-163685` moving from 0.0694 / 0.0669 to 0.0391), and 4-row curated mapping off A→Z (152 significant; `R-HSA-163685` = 0.0397).
3. Exact 3.15M-mapping BH partition (145 Included, 7 Reversible, 1,412 Excluded), non-local cross-pathway BH rank coupling on `R-HSA-114604` (fails 8 of 32 worlds at BH 0.05006 even with `PLCG2` pinned; settled by pinning off-pathway `RUNX1` or `PLCB1`), exact 4-row settlement (152 Included, 0 Open, 1,412 Excluded across 196,608 remaining assignments), and exact BY 5% partition (68 Included, 1 Reversible [`R-HSA-112314`, exact BY 0.04786–0.08347], 1,495 Excluded).
4. Narrowed GMT-annotated background parity matching `clusterProfiler::enricher()` (`N = 7,642`, `M = 1,552`: 79 A→Z vs. 82 Z→A, 3 flips: `R-HSA-112314`, `R-HSA-9662851`, `R-HSA-9664433`).

To run the base-R hypergeometric baseline (plus optional `clusterProfiler::enricher()` if installed):

```bash
Rscript run_enrichment_mapping_baseline.R inputs
```

## Key Measured Results

| Summary (`M = 1,564` Reactome Release 98 pathways, `N = 14,001`) | A→Z / Z→A Baseline | Lixiviant Live Workflows (`3.15M` legal mappings) |
| :--- | :--- | :--- |
| BH 5% invariant pathways | Mixed into point lists (145 A→Z, 151 Z→A, 151 uncollapsed) | **145 Included · 1,412 Excluded** (pre-curation `audit-enrichment` settles 145 / 1,407 + 12 screen open; `joint-enrichment.v1` settles all 5 near-boundary controls as Excluded) |
| BH 5% reversible pathways | 6 A→Z vs. Z→A flips (misses `R-HSA-163685`) | **7 Reversible** (all 6 sort flips + `R-HSA-163685`, 0.0391 canonical) |
| Non-local BH rank coupling (`R-HSA-114604`) | Single in-pathway ambiguous gene (`PLCG2`) | Fails **8/32 remaining worlds** (0.05006) with `PLCG2` alone; `functional.curation.v1` proves minimum cost of **2 pinned rows** (`PLCG2` + off-pathway `RUNX1`), confirmed reversal cost 2 by `functional.joint-enrichment.v1` |
| Minimum curation set (`functional.curation.v1`) | No prioritization across 21 ambiguous DEGs | Exact **4-row set** (`PLCB1`, `CACNA1C`, `RUNX1`, `PLCG2`); curated `audit-enrichment` settles to **152 Included · 0 Open · 1,412 Excluded** (17 rows untouched) |
| BY 5% FDR across 3.15M mappings | Not evaluated by default | **68 Included · 1 Reversible** (`R-HSA-112314`, BY 0.04786–0.08347) **· 1,495 Excluded**; `functional.curation.v1` proves minimum cost of **1 pinned row** (`PLCB1`) protects BH + BY jointly |
| Simultaneous lower discovery count (`functional.joint-enrichment.v1`) | Not evaluated by default | **47 / 1,564** (`0/7` reversible BH pathways; `alpha = 0.05`, per-pathway tail bound `tail_le = 1e-4`, descriptive-only scope) |
| Live Reactome Release 99 check (`M = 1,573`, checked 2026-12-20) | 146 A→Z vs. 152 Z→A (canonical 153) | Preserves identical **6** A→Z/Z→A flips + hidden 7th flip `R-HSA-163685` (0.0396) + **8/32** `R-HSA-114604` coupling |

## Files Included

- `verify_mapping_flips.py`: Standalone Python 3 standard-library zero-Lixiviant verifier (`~0.4 s`, exit code `0`).
- `run_enrichment_mapping_baseline.R`: Standalone base-R reproduction script (plus optional `clusterProfiler::enricher()`).
- `inputs/universe.tsv`, `inputs/query.tsv`, `inputs/mapping.tsv`, `inputs/pathways.gmt`: Frozen public input tables derived from GSE52778, Bioconductor 3.24 `org.Hs.eg.db` 3.24.6, and Reactome Release 98.
- `lixiviant_request.json`: Documented public `functional.audit-enrichment` v2 request manifest matching `inputs/`.
- `pathway_comparison_summary.csv`: Complete 1,564-row sanitized table comparing A→Z, Z→A, canonical, exact 3.15M BH & BY ranges, and Lixiviant pre-curation vs. curated-4 audit decisions.
- `ambiguous_identifier_ledger.csv`: All 21 ambiguous selected Ensembl IDs with A→Z choice, Z→A choice, candidate symbols, impacted Open pathways, and curation priority.
- `results/baseline_summary.csv`: Summary of all matched BH, BY, canonical, uncollapsed, and `clusterProfiler::enricher()`-equivalent baseline counts.
- `results/wave2_curation_summary.csv`: Sanitized `functional.curation.v1` minimum-cost pinning results across all 10 focal and control pathways (BH and BH+BY).
- `results/wave2_joint_frontier_summary.csv`: Sanitized `functional.joint-enrichment.v1` BH frontier results (including all 5 near-boundary Excluded controls and `R-HSA-114604` non-local coupling) and descriptive-only `simultaneous` lower counts.
- `figures/enrichment-sort-flip.png` & `figures/enrichment-mapping-fork.png`: Publication dark-plate figures (`1600×900`).
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`: Agent navigation contract, reusable verification skill, and full provenance with SHA-256 digests and licenses.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
- **Lixiviant Workflows:**
  - `functional.audit-enrichment` v2: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.curation.v1` v1: https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` v1: https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Upstream Baseline Tools:** `org.Hs.eg.db` v3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `AnnotationDbi` v1.76.1 (https://bioconductor.org/packages/AnnotationDbi/), `DESeq2` v1.54.2 (https://bioconductor.org/packages/DESeq2/), `clusterProfiler` v4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `airway` v1.34.0 (https://bioconductor.org/packages/airway/), Reactome Human Pathways Release 98 & 99 (https://reactome.org/)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); Reactome Knowledgebase (DOI https://doi.org/10.1093/nar/gkad1025 & https://doi.org/10.1093/nar/gkaf1223, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); `org.Hs.eg.db` (`Artistic-2.0` https://opensource.org/license/artistic-2-0)
