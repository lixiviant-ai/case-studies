# Functional enrichment case studies

Which pathway findings hold across plausible gene mappings?

- [Sorting your mapping table flips which pathways pass 5% FDR](identifier-mapping-enrichment-flips/): On Himes et al. (2014) human airway RNA-seq (`GSE52778`) tested against 1,564 Reactome Release 98 pathways using Bioconductor 3.24 `org.Hs.eg.db` 3.24.6, reversing A→Z vs. Z→A sort order before deduplicating 1-to-many Ensembl IDs flips 6 pathways across 5% BH FDR—and both sorts miss a seventh (`Integration of energy metabolism`, which passes at 0.039 once canonical symbols are kept). Auditing all 3.15 million legal mappings, Lixiviant confirms 1,557 pathways (99.6%) invariant and isolates 7 Open calls that settle to zero once 4 rows are curated. [Read the article](https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/).

[Workflow documentation](https://lixiviant.ai/docs/modules/functional/)
