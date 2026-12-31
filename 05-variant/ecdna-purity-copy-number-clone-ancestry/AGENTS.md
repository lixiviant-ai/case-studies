# AGENTS.md: Operational Guide for Automated Agents

This file guides coding agents and scientific assistants inspecting, checking, and routing questions from the `ecdna-purity-copy-number-clone-ancestry` companion package without conflating separate cohorts or uploading restricted patient files.

## 1. Hard Scientific and Compliance Guardrails

1. **Keep the four evidence layers strictly separate:** Keep Layer 1 hypothetical teaching constructions (`results/hypothetical_dosage.csv`, the 400 to 300 falling-marker-VAF variant, and 100-cell overlap 0 to 40), Layer 2 pinned cohort summaries (`graph_spans.csv`, `dilution_pairs.csv`, `paired_modes.csv`) plus local HGSOC `p2` four-row arithmetic (`selected_counts.csv`, `regional_contrasts.csv`, `same_bulk_mixtures.csv`, `purity_sensitivity.csv`), Layer 3 offline synthetic examples (`tables/synthetic_workflow_verification.csv`, 16 examples across four workflows; `phylo.migration` stays outside the 16), and Layer 4 public workflow contracts (`tables/live_workflow_contracts.json`) explicitly separated in all outputs.
2. **Never attribute ecDNA to HGSOC `p2` or describe spatial regions as time points:** Case `p2` right-ovary regions `ro1` and `ro2` are spatial biopsies whose four selected rows contain no ecDNA measurement. State "lower in `ro2` than in `ro1`" or "higher in `ro2`", never temporal "drops" or "rises".
3. **Never upload patient or controlled-access files:** Review [Lixiviant Terms](https://lixiviant.ai/terms/) before preparing any upload. Clinical records, individual human genomes or genetic variants, identifiable donor files, and controlled-access archives stay strictly offline. The `p2` rows were calculated locally without uploading patient data.
4. **Never clip incompatible multiplicity estimates silently:** For *ESRRG* in `ro1`, m = 1 gives a point carrier fraction of 100.44% while the lower 95% Wilson VAF endpoint yields 94.91%. Flag point incompatibility explicitly and examine count uncertainty before discarding m = 1.
5. **Preserve exact denominators and disjoint archived intervals:** At 20 kb, the archived span model separated 2 of all 34 cyclic graphs (both HCC827 amplicons 2 and 3 among the 12 cyclic graphs without an ecDNA label; 6,506 and 6,144 bp thresholds, cycle lengths 1 bp shorter). Never join the three archived pinned `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e` broad-model *ESRRG* intervals ([-0.7063, -0.5226], [-0.4126, -0.0844], [+0.0519, +0.2694]), all of which exclude zero. Note that archived CONIPHER, Pairtree, Orchard, and PhyClone (outlier model) tree comparisons summarize the most frequent relation among mapped mutation pairs and group both ancestry directions together (`wgs` = whole-genome counts; `wgs_t` = targeted counts substituted for shared variants), differing on 14 of 24 pairs per sequencing mode (15 of 24 across the union).

## 2. Zero-Login Local Verification Commands

Run these read-only checks from this directory using Python 3.9+ standard library only (zero API keys, zero network calls):

```powershell
python -B verify_ecdna_decision_guide.py
```

To check all 10 pinned public CSV SHA-256 digests and replay `recheck.py` against a checkout of `lixiviant-ai/case-studies` at commit `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e`:

```powershell
python -B verify_ecdna_decision_guide.py --repo "<path-to-pinned-case-studies>"
```

## 3. Public Lixiviant Workflows and Exact Routing

Browse contracts without an API key via [Lixiviant Quickstart](https://lixiviant.ai/docs/quickstart/) or [Lixiviant MCP](https://lixiviant.ai/docs/mcp/). Always request a free quote (requiring a scoped key for eligible files) and pause for explicit user confirmation before accepting any paid run ([Pricing](https://lixiviant.ai/pricing/): USD 10 introductory pack of 50 credits; USD 300 standard pack of 1,000 credits; a completed result can be billable even if the question remains unresolved).

| Analytical question | Public workflow ID | Indicative credits | Exact documentation URL |
| :--- | :--- | ---: | :--- |
| Amplicon graph circularity vs. HSR, or bulk CNA/VAF multiplicity | `variant.analyze_tumor_cna` | 5 | https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/ |
| Minimum-cost distinguishing follow-up assay selection | `variant.design_distinguishing_assay` | 5 | https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/ |
| Multi-region bulk clone ancestry or shared WGD | `phylo.tumor.clones` | 15 | https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/ |
| Loss-aware single-cell clade lineage inference | `phylo.tumor.sc_cna` | 10 | https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/ |
| Organ-to-organ metastatic seeding route parsimony (outside the 16 examples) | `phylo.migration` | 15 | https://lixiviant.ai/docs/modules/phylogenetics/migration/ |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-purity-copy-number-clone-ancestry/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
- **Upstream Baseline Software:** AmpliconArchitect 1.3.r5 (https://github.com/AmpliconSuite/AmpliconArchitect), CoRAL 2.2.0 (https://github.com/AmpliconSuite/CoRAL), AmpliconClassifier 2.0.1 (https://github.com/AmpliconSuite/AmpliconClassifier), ASCAT 3.2.0 (https://github.com/VanLoo-lab/ascat), FACETS 0.6.2 (https://github.com/mskcc/facets), PURPLE 4.4 (https://github.com/hartwigmedical/hmftools), PyClone-VI 0.2.0 (https://github.com/Roth-Lab/pyclone-vi), CONIPHER (https://github.com/McGranahanLab/CONIPHER), Pairtree (https://github.com/morrislab/pairtree), Orchard (https://github.com/morrislab/orchard), PhyClone (https://github.com/Roth-Lab/PhyClone)
- **Primary Datasets & Licenses:** Hurtado & Roth (2025) Zenodo record 15065504 (https://doi.org/10.5281/zenodo.15065504, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/), McPherson et al. (2016) (https://doi.org/10.1038/ng.3573), AmpliconRepository `PRJNA506071` / `PRJNA1110283` (CC BY 4.0), FDA SEQC2 HCC1395/HCC1395BL (https://doi.org/10.1038/s41587-021-00993-6, NCBI policies https://www.ncbi.nlm.nih.gov/home/about/policies/)
