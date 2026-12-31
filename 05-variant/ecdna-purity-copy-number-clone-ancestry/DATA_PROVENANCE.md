# Data Provenance, Licensing, and Verification Scope

This companion folder supports the canonical analysis [Can bulk sequencing show that an ecDNA-positive clone shrank?](https://lixiviant.ai/analyses/ecdna-purity-copy-number-clone-ancestry/). All shipped tables separate four evidence layers cleanly: (1) original hypothetical teaching constructions (including the 400 to 300 falling-marker-VAF variant), (2) pinned public summaries from commit `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e` plus a new four-row local calculation on HGSOC case `p2`, (3) 16 offline synthetic examples across four workflows (`phylo.migration` stays outside the 16), and (4) public workflow documentation contracts. No patient sequencing files, raw BAM/FASTQ archives, or private service logs are redistributed or uploaded.

## 1. Pinned Public Datasets and License Terms

Every secondary summary table traces to ten SHA-256-verified CSV files recorded in `sources.json` at [lixiviant-ai/case-studies commit `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e`](https://github.com/lixiviant-ai/case-studies/tree/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e). Repository code and documentation carry the repository license, while third-party datasets retain their upstream terms.

### A. Amplicon Physical Localization (Layer 2A)

- **Upstream Projects:** [Wu et al. (2019)](https://doi.org/10.1038/s41586-019-1763-5) (`PRJNA506071`, [COLO320 DM and HSR v3](https://ampliconrepository.org/project/6af24d06ae2ff813c362ae2c)) and [Zhu et al. (2024)](https://doi.org/10.1101/gr.279131.124) (`PRJNA1110283`, [CoRAL cell lines v2](https://ampliconrepository.org/project/6af2505dcc6137830562b20e)), indexed through AmpliconSuite and AmpliconRepository ([Luebeck et al., 2026](https://doi.org/10.1038/s41592-026-03264-x)).
- **License:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as recorded in the pinned [ecDNA versus HSR provenance file](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/ecdna-hsr-amplicon-ties/DATA_PROVENANCE.md).
- **Scope and Denominators:** 107 amplicon feature rows regroup by project, sample, and amplicon into 103 distinct GRCh38 graphs across 24 distinct sample labels (26 project-sample records because COLO320DM and COLO320HSR appear in both projects). The separate hg19 GBM39 demonstration stays outside these totals. Of 34 graphs with explicit cycles, 22 carry at least one ecDNA label from AmpliconClassifier (keeping zero-explicit-cycle `PC3HSR_mono_amplicon7` separate). Modeled spans separated 0 of 22 ecDNA-labeled cyclic graphs at 150 bp, 20 kb, 50 kb, or 100 kb without a distinguishing host junction (`GBM39HSR_amplicon1` modeled thresholds 525,272 and 1,257,431 bp). At 20 kb, the modeled span separated 2 of all 34 cyclic graphs (both HCC827 amplicons 2 and 3 among the 12 cyclic graphs without an ecDNA label, with 6,506 and 6,144 bp thresholds and cycle lengths 1 bp shorter).
- **Archived Pipeline Versions:** AmpliconArchitect 1.3.r5 ([GitHub](https://github.com/AmpliconSuite/AmpliconArchitect), [Deshpande et al., 2019](https://doi.org/10.1038/s41467-018-08200-y)), CoRAL 2.2.0 ([GitHub](https://github.com/AmpliconSuite/CoRAL), [Zhu et al., 2024](https://doi.org/10.1101/gr.279131.124)), and AmpliconClassifier 2.0.1 ([GitHub](https://github.com/AmpliconSuite/AmpliconClassifier)).

### B. Physical DNA Dilutions and Purity-Ploidy Sensitivity (Layer 2B)

- **Upstream Material:** FDA SEQC2 HCC1395 and HCC1395BL 30x physical mixture series (`SPP_GT_1-1_1` at 50% tumor DNA and `SPP_GT_1-4_1` at 20% tumor DNA) from the [NCBI SEQC2 FTP archive](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/SPP/30X/), described in [Fang et al. (2021)](https://doi.org/10.1038/s41587-021-00993-6) and [Masood et al. (2024)](https://doi.org/10.1186/s13059-024-03294-8).
- **License and Policy Notice:** Consented NIST-FDA reference cell line; [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) distinguish U.S. government work from third-party materials. Raw sequencing archives are not redistributed here. See the pinned [HCC1395 provenance file](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/hcc1395-purity-ploidy-cna-aliases/DATA_PROVENANCE.md).
- **Archived Pipeline Versions and Grid Scope:** Evaluated on 357 windows of 50 kb (17.85 Mb, 500 matched SNVs) using ASCAT 3.2.0 ([GitHub](https://github.com/VanLoo-lab/ascat), run without GC or replication-timing corrections), FACETS 0.6.2 ([GitHub](https://github.com/mskcc/facets)), PURPLE 4.4 ([GitHub](https://github.com/hartwigmedical/hmftools), also using genome-wide somatic calls), and single-cluster beta-binomial PyClone-VI 0.2.0 ([GitHub](https://github.com/Roth-Lab/pyclone-vi), [Gillis & Roth, 2020](https://doi.org/10.1186/s12859-020-03919-2)). At fixed read counts, narrower purity ranges raised individual loci ruling out a 50-point CCF drop from 0 of 8 to 3 of 8 plus the deduplicated 4-locus CN (2,0) pool while all 8 allowed zero change.

### C. Multi-Region HGSOC Counts and Four-Tool Tree Comparison (Layers 2C and 2D)

- **Upstream Material:** High-grade serous ovarian cancer multi-region dataset originally published by [McPherson et al. (2016)](https://doi.org/10.1038/ng.3573) and packaged as `HGSOC.tar.gz` in PhyClone Benchmarking datasets v3 by Emilia Hurtado and Andrew Roth on 21 March 2025 ([Zenodo record 15065504](https://zenodo.org/records/15065504), [DOI](https://doi.org/10.5281/zenodo.15065504)).
- **License and Adaptation Disclosure:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The four summary rows in `selected_counts.csv` transcribe public read counts, allele-specific copy states, and purity estimates for HGSOC case `p2` right-ovary regions `ro1` and `ro2`, shortening region labels, omitting genomic coordinates, computing new conditional carrier fractions, constructing compatible cell mixtures using unrounded shares (forward-VAF parity below 1e-12; printed percentages rounded), and rendering dark-plate figures. The upstream authors have not endorsed these adaptations.
- **Strict Local-Calculation and Scope Boundary:** These two spatial tumor regions contain no ecDNA measurement and were calculated locally without uploading patient data. Archived `p2` paired-CCF intervals ([-0.4126, -0.0844], three disjoint site-specific *ESRRG* intervals excluding zero, and [-0.9748, -0.0837] for *GLIS3*), archived three-site `phylo.tumor.clones` summaries, and archived assay-design scenario weights (infeasible, 5, 2) come strictly from pinned commit `0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e` summaries.
- **Archived Four-Tool Tree Comparison (24 Matched Pairs Across `p2`, `p3`, `p9`):** The archived comparison reads trees from CONIPHER ([GitHub](https://github.com/McGranahanLab/CONIPHER), [Grigoriadis et al., 2024](https://doi.org/10.1038/s41596-023-00913-9)), Pairtree ([GitHub](https://github.com/morrislab/pairtree), [Wintersinger et al., 2022](https://doi.org/10.1158/2643-3230.bcd-21-0092)), Orchard ([GitHub](https://github.com/morrislab/orchard), [Kulman et al., 2024](https://doi.org/10.1371/journal.pcbi.1012653)), and PhyClone with outlier modeling ([GitHub](https://github.com/Roth-Lab/PhyClone), [Hurtado et al., 2025](https://doi.org/10.1093/bioinformatics/btaf344)). It summarizes the most frequent relation among mapped mutation pairs and groups both ancestry directions together across whole-genome counts (`wgs`) and targeted counts substituted for shared variants (`wgs_t`), finding discordant labels on 14 of 24 pairs per sequencing mode (13 both, `p3` B-F only in `wgs_t`, `p9` A-C only in `wgs`, 9 neither; 15 of 24 across the union).

## 2. Original Synthetic Layers (Layers 1 and 3)

1. **Layer 1 Hypothetical Teaching Constructions (`results/hypothetical_dosage.csv`):** Original 1,000-cell dosage table (600 cancer cells, 300 marker A-positive cells at 15% VAF; 4.4 baseline versus three tied 3.2 second-sample alternatives), the 400 to 300 falling-marker-VAF variant (20% to 15% VAF, 66.7% to 50.0% lineage share, all three carrier counts still fitting inside 300 A-positive cells), and 100-cell overlap bounds (40 ecDNA-positive, 50 marker A-positive, overlap 0 to 40). These are purely arithmetic constructions, not biological observations or service runs.
2. **Layer 3 Offline Synthetic Examples (`tables/synthetic_workflow_verification.csv`):** 16 offline synthetic examples across four workflows (`variant.analyze_tumor_cna` 7, `phylo.tumor.clones` 3, `phylo.tumor.sc_cna` 3 noting 0 A-before-E gain orders under loss budget 1, and `variant.design_distinguishing_assay` 3 selecting FISH plus a joint single-cell readout distinguishing ecDNA from chromosomal amplification at illustrative relative cost 7, or 3 post-localization, separate from archived 5/2 weights and API credits). `phylo.migration` stays outside the 16 examples. These examples illustrate conditional behavior without estimating live success rates, clinical accuracy, or minimum experimental read counts.

## 3. Shipped Tables and Integrity Manifests

| File | Layer | Description |
| :--- | :--- | :--- |
| `selected_counts.csv` | Layer 2C | Four HGSOC `p2` summary rows (*ESRRG* and *GLIS3* in `ro1` and `ro2`, ecDNA unmeasured). |
| `results/hypothetical_dosage.csv` | Layer 1 | Four hypothetical dosage rows tying mean target copies per sampled cell at 3.2. |
| `results/regional_contrasts.csv` | Layer 2C | Local fixed-purity CCF contrasts (`ro2` minus `ro1`) and marginal Wilson read-count sensitivity rectangles. |
| `results/same_bulk_mixtures.csv` | Layer 2D | Constructed m = 2 nested and disjoint cancer-cell shares matching `ro1` and `ro2` VAFs using unrounded shares. |
| `results/purity_sensitivity.csv` | Layer 2D | Conditional `ro1` disjoint purity boundary (46.23% observed, 40.31% to 53.48% marginal Wilson endpoints). |
| `results/graph_spans.csv` | Layer 2A | 14-row modeled span summary across 22 ecDNA-labeled cyclic graphs and all 34 cyclic graphs. |
| `results/dilution_pairs.csv` | Layer 2B | Wide versus narrower purity CCF difference intervals across 8 single loci and 2 pools. |
| `results/paired_modes.csv` | Layer 2D | 24 matched HGSOC clone pairs across `wgs_t` and `wgs` (14 discordant per mode, 15 in union). |
| `tables/synthetic_workflow_verification.csv` | Layer 3 | 16 offline synthetic examples across four workflows. |
| `tables/live_workflow_contracts.json` | Layer 4 | Public workflow documentation contracts for five workflows (`phylo.migration` outside the 16 examples). |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-purity-copy-number-clone-ancestry/
- **Companion Analyses:**
  - ecDNA versus HSR: https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
  - SEQC2 HCC1395 Dilutions: https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/
  - Multi-Region Bulk VAF and Subclone Phylogeny: https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/
  - Organ Metastasis Route Aliases: https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
- **Platform Docs & Terms:** [Quickstart](https://lixiviant.ai/docs/quickstart/), [MCP Guide](https://lixiviant.ai/docs/mcp/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Primary Datasets & Licenses:** [Hurtado & Roth (2025) Zenodo 15065504](https://doi.org/10.5281/zenodo.15065504) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)), [McPherson et al. (2016)](https://doi.org/10.1038/ng.3573), [Wu et al. (2019)](https://doi.org/10.1038/s41586-019-1763-5) (`PRJNA506071`), [Zhu et al. (2024)](https://doi.org/10.1101/gr.279131.124) (`PRJNA1110283`), [Fang et al. (2021)](https://doi.org/10.1038/s41587-021-00993-6) ([NCBI Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/))
