# Epigenomics case studies

Which pathway findings depend on how enhancers are assigned to genes?

- [Linking enhancers to a single gene invents false pathways—tested against 10,356 K562 CRISPRi perturbations](enhancer-to-gene-pathway-mirages/): Benchmarking Nearest-TSS and Top-1 ABC against 10,356 physical K562 CRISPRi perturbations (Gschwind et al., *Nature* 2026; ENCODE-rE2G) across 214 active distal enhancers and 650 Reactome pathways shows 75.0%–83.3% false-positive rates driven by 95 non-regulatory bystanders (44.4%) alongside persistent megakaryocyte/platelet lineage misses driven by β-globin LCR HS2 multi-gene pleiotropy. Auditing candidate links before perturbation with `epigenomics.e2g.robustness-audit.v1` holds every disputed call open and shows perturbing only 58 pathway-touching enhancers resolves all three true K562 pathways. [Read the article](https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/).

[Workflow documentation](https://lixiviant.ai/docs/modules/epigenomics/)
