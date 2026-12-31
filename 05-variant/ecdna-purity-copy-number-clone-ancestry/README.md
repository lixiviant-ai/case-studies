# Can bulk sequencing show that an ecDNA-positive clone shrank?

[Read the Lixiviant decision guide](https://lixiviant.ai/analyses/ecdna-purity-copy-number-clone-ancestry/)

A lower average target copy number can arise from fewer cells carrying extrachromosomal DNA (ecDNA), fewer target copies per carrier, or both. In the teaching example, the same decrease in average copy number fits a carrier share that halves, stays constant or doubles. The three source studies illustrate separate parts of the question. None follows an ecDNA-positive lineage over time.

## Check the examples locally

Use Python 3.9 or later with the standard library. From this folder, run

```powershell
python -B verify_ecdna_decision_guide.py
```

This checks the local calculations and recorded summaries without a network connection, account, upload or API key.

For the source comparison, use a separate checkout of [lixiviant-ai/case-studies at the source revision](https://github.com/lixiviant-ai/case-studies/tree/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e). Run the command from the new companion directory, replacing the placeholder path with the root of the older checkout.

```powershell
python -B verify_ecdna_decision_guide.py --repo "<path-to-pinned-case-studies>"
```

The source comparison uses the ten CSV digests in [sources.json](sources.json), rebuilds seven result tables with [recheck.py](recheck.py) and checks their bytes against [results](results/). Preserve the source files’ original line endings. This comparison starts from published summaries. It does not refit the original callers, analyze raw reads or submit a hosted job.

## What each example establishes

### 1. Hypothetical cell counts

The [dosage table](results/hypothetical_dosage.csv) uses 1,000 sampled cells, 600 cancer cells and a separate marker present in 300 cancer cells. The marker variant allele fraction (VAF) stays at 15% in this table. The mean target copy count falls from 4.4 to 3.2 per sampled cell in all three alternatives, while the share of cancer cells carrying ecDNA goes from 25% to 12.5%, 25% or 50%.

The article also varies the initial marker count by hand. With 400 marker-positive cells at baseline and 300 at follow-up, marker VAF falls from 20% to 15%. Every second-sample carrier count still fits inside those 300 cells. This variant leaves the dosage table unchanged.

The separate overlap example assumes 40 ecDNA carriers and 50 marker-positive cells per 100 cancer cells. From those counts alone, 0 to 40 cells could carry both.

### 2. Published summaries and local calculations

| Data and unit of analysis | Check | Relevant tables |
| :--- | :--- | :--- |
| Amplicon localization, GRCh38 | Of 103 graphs, 34 contain an explicit cycle. Among 22 cyclic graphs labeled ecDNA, 0 separated ecDNA from a chromosomal homogeneously staining region (HSR) at modeled spans of 150 bp, 20 kb, 50 kb or 100 kb without a distinguishing host junction. At 20 kb, 2 of all 34 cyclic graphs separated. Those two were HCC827 amplicons 2 and 3, both among the other 12 cyclic graphs. | [Graph spans](results/graph_spans.csv) and [source graph identities](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/ecdna-hsr-amplicon-ties/amplicon_audit_benchmark.csv) |
| SEQC2 HCC1395/HCC1395BL physical DNA mixtures | At ploidy 3.05, 50% and 20% tumor DNA by mass correspond to 39.60% and 14.08% expected cellular purity. Narrowing purity ranges raised the number of individual loci excluding a 50-percentage-point drop in cancer cell fraction (CCF) from 0/8 to 3/8. All 8 allowed zero change under both settings. The CN (2,0) pool also excluded that drop after anchoring. The two pools reuse individual loci. | [Dilution comparisons](results/dilution_pairs.csv) and [source purity estimates](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/hcc1395-purity-ploidy-cna-aliases/results/dilution_purity_ploidy_comparison.csv) |
| High-grade serous ovarian cancer (HGSOC) case `p2`, four published rows | These are two spatial regions. The four rows contain no ecDNA measurement. At fixed regional purities and copy states, the estimated *ESRRG* difference (`ro2` minus `ro1`) is −17.92 percentage points with two mutant copies in both regions and +14.38 points with two in `ro1` and one in `ro2`. *GLIS3* gives −39.95 points with two copies in both. | [Selected rows](selected_counts.csv) and [regional contrasts](results/regional_contrasts.csv) |
| Same four rows, constructed cell mixtures | With two mutant copies per carrier, nesting and disjoint groups reproduce the same marker VAFs at full precision. In `ro1` overlap is 45.66% or zero. For the observed read fractions the disjoint sum equals 100% at 46.23% purity. Using both lower or both upper marginal Wilson endpoints moves that boundary to 40.31% or 53.48%. | [Mixtures](results/same_bulk_mixtures.csv) and [purity sensitivity](results/purity_sensitivity.csv) |
| 24 matched clone pairs from `p2`, `p3` and `p9` | At least two of four archived relation labels differed on 14/24 pairs in each mode. Of the 24, 13 split in both modes, `p3` B–F only in `wgs_t`, `p9` A–C only in `wgs`, and 9 in neither. A split measures disagreement. It does not establish which call was correct. | [Matched modes](results/paired_modes.csv) and [original four-tool calls](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/summary_tables/hgsoc_tool_concordance.csv) |

**How to interpret the ranges.** The new local calculations vary variant allele fractions (VAFs) within marginal 95% Wilson intervals. Their sensitivity ranges have no joint 95% confidence guarantee. Use the original counts for full-precision checks. The [archived paired CCF intervals](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/summary_tables/variant_tumor_cna_summary.csv) use broader assumptions. All three reported *ESRRG* intervals exclude zero even though they allow opposite directions.

**How to interpret the caller comparisons.** The [SEQC2 PyClone-VI comparison](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/hcc1395-purity-ploidy-cna-aliases/results/pyclone_ccf_flips.csv) used a single fitted cluster and a 0.90 clonal threshold. With the beta-binomial model at 20% tumor DNA, changing PURPLE inputs to ASCAT inputs moved all 500 matched variants from clonal to subclonal. PURPLE versus FACETS at 20% and PURPLE versus ASCAT at 50% each changed 0 of 500. These are shared cluster labels.

The [HGSOC comparison script](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/run_baseline.py) reads archived trees from CONIPHER, Pairtree, Orchard and PhyClone with outlier modeling. It compares the most frequent relation among mapped mutation pairs, grouping both ancestry directions together. The `wgs_t` mode substitutes targeted counts at shared variants. The `wgs` mode uses whole-genome counts alone.

### 3. Offline synthetic examples

The [workflow table](tables/synthetic_workflow_verification.csv) records 16 synthetic examples across four workflows. Seven cover tumor copy number or amplicon interpretation, three cover bulk ancestry, three cover single-cell clades and three cover assay choice. These examples show conditional outcomes. They do not estimate live success rates, establish clinical accuracy or set minimum experimental read counts.

The illustrative assay menu assigns relative cost 7 to fluorescence in situ hybridization (FISH) plus a joint single-cell measurement, and 3 to the remaining measurement after localization is given. The result depends on the assumed discriminatory power and weights. These units are separate from API credits and from the earlier [HGSOC assay menu](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/summary_tables/variant_assay_design_summary.csv).

### 4. Public workflow documentation

The [contract snapshot](tables/live_workflow_contracts.json) lists five workflows. The fifth, migration, is a related question for lineages labeled by anatomical site. It is outside the 16 examples.

- [`variant.analyze_tumor_cna`](https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/)
- [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/)
- [`phylo.tumor.clones`](https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/)
- [`phylo.tumor.sc_cna`](https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/)
- [`phylo.migration`](https://lixiviant.ai/docs/modules/phylogenetics/migration/)

Use the `p2` summary rows locally only. Do not submit individual genomes, variants, clinical or health records, identifiable data or controlled-access material. Consult the [research terms](https://lixiviant.ai/terms/), [quickstart](https://lixiviant.ai/docs/quickstart/), [MCP guide](https://lixiviant.ai/docs/mcp/) and [pricing](https://lixiviant.ai/pricing/) before using eligible inputs.

## Figures

![Left panel, four rows from two ovarian tumor regions in case p2 contain no ecDNA measurement. The estimated ESRRG carrier fraction in ro2 is 17.9 percentage points lower than in ro1 with two mutant copies in both, or 14.4 points higher with one in ro2. GLIS3 is 40.0 points lower with two copies in both. Right, a separate hypothetical example shows 4.4 to 3.2 mean target copies per sampled cell as the ecDNA carrier share among cancer cells goes from 25% to 12.5%, 25% or 50%.](figures/ecdna-carrier-fraction-hero.png)

![Top, constructed mixtures fit the same two marker fractions in each p2 region. In ro1, 45.7% or zero of the cancer cells carry both markers. These rows do not measure ecDNA. Below, separate studies use different outcomes. The span model separated 0 of 22 ecDNA-labeled cyclic graphs at the four tested spans without a host junction. At 20 kb it separated 2 of all 34 cyclic graphs, both from HCC827. Narrowing purity ranges ruled out a 50-point drop at 3 of 8 loci, up from 0 of 8. Among four tools, labels differed for 14 of 24 clone pairs per mode.](figures/ecdna-carrier-overlap-square.png)

See [figure instructions](figures/README.md) and [captions](figures/Captions.md) for data sources, rendering dependencies and commands. The bar groups represent different questions and denominators. They have no shared accuracy scale.

## Sources and related analyses

See [data provenance](DATA_PROVENANCE.md), [source digests](sources.json) and [file checksums](SHA256SUMS.txt) for the source and file records. The 4 selected HGSOC `p2` rows were transcribed from published summaries, shortened to the columns needed here and used for new conditional calculations. The graph summaries were regrouped by project, sample and amplicon.

- [ecDNA versus HSR](https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/) draws on the [COLO320 DM and HSR GRCh38 collection](https://ampliconrepository.org/project/6af24d06ae2ff813c362ae2c) and [CoRAL cell lines](https://ampliconrepository.org/project/6af2505dcc6137830562b20e) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Wu et al.](https://doi.org/10.1038/s41586-019-1763-5) and [Zhu et al.](https://doi.org/10.1101/gr.279131.124).
- [HCC1395 dilution analysis](https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/) uses [FDA SEQC2 physical mixtures](https://doi.org/10.1038/s41587-021-00993-6). See the [upstream provenance](https://github.com/lixiviant-ai/case-studies/blob/0d7dcd9fa33358a39d7ec0f10e69a37e5d04226e/05-variant/hcc1395-purity-ploidy-cna-aliases/DATA_PROVENANCE.md) and [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).
- [Bulk VAF and ancestry](https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/) uses [McPherson et al.](https://doi.org/10.1038/ng.3573) and the [Hurtado and Roth PhyClone benchmark, v3](https://doi.org/10.5281/zenodo.15065504), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [PhyClone paper](https://doi.org/10.1093/bioinformatics/btaf344) describes both sequencing modes.
- [Metastasis route alternatives](https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/) addresses a separate question once anatomical site labels are available.

### Upstream software

The graph archives used [AmpliconArchitect](https://github.com/AmpliconSuite/AmpliconArchitect), [CoRAL](https://github.com/AmpliconSuite/CoRAL) and [AmpliconClassifier](https://github.com/AmpliconSuite/AmpliconClassifier). The dilution analysis used [ASCAT](https://github.com/VanLoo-lab/ascat), [FACETS](https://github.com/mskcc/facets), [PURPLE](https://github.com/hartwigmedical/hmftools) and [PyClone-VI](https://github.com/Roth-Lab/pyclone-vi). The archived tree comparison used [CONIPHER](https://github.com/McGranahanLab/CONIPHER), [Pairtree](https://github.com/morrislab/pairtree), [Orchard](https://github.com/morrislab/orchard) and [PhyClone](https://github.com/Roth-Lab/PhyClone).
