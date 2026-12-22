# Agent Instructions: SEQC2 HCC1395 Purity-Ploidy and Copy-Number Alias Audit

This guide provides deterministic verification commands, live public Lixiviant workflow contracts, and immutable scientific caveats for AI coding agents inspecting or extending this companion repository.

## Public Lixiviant Workflows Exercised

- `variant.analyze_tumor_cna` (https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/): Quantify SNV multiplicity aliasing across 14 audited 256-SNV and 242-SNV tiers (100%, 50%, 20%, and 10% SEQC2 dilutions), and compute paired longitudinal delta CCF bounds across 23 live paired runs (21 exported in `results/longitudinal_purity_vs_cn_ties.csv`, including the deduplicated CN=(2,0) four-locus LOH pool and 100% *TP53* self-control). The same workflow enumerates strict monoclonal shared-trunk explanations on the idealized three-sample integer-CN model (8 matching explanations with BAF and phasing; 2 on the 96% positive control) and counts compatible whole-genome duplication (WGD) versus non-WGD paths on the stylized 3-clone WGD history model.
- `variant.design_distinguishing_assay` (https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/): Select minimum-cost follow-up assays and evaluate noisy-channel worst-case (minimax) error rates across short-read WGS, FISH/flow ploidy anchoring, phased long-read linkage, and single-cell DNA menus (9 runs).

Browse the public workflow directory at https://lixiviant.ai/workflows and MCP integration instructions at https://lixiviant.ai/mcp.

## Deterministic Verification Commands

Run the standalone zero-dependency Python 3 verifier before citing any derived number:

```bash
python3 -B verify_hcc1395_aliases.py
```

Expected exit code is 0 in under 1 s with zero `__pycache__` directories created. All plotted figure values trace strictly to `results/*.csv` and `data/hcc1395_showcase_summary.json` and can be re-rendered via `figures/render_figures.py` with Inter and Source Serif 4 fonts available in `LIXIVIANT_FONT_DIR`.

## Mandatory Scientific Caveats (Do Not Drop or Soften)

1. **DNA-mass vs. cellular purity conversion:** Under HCC1395's consensus autosomal ploidy 3.05 (karyotype range 2.78 to 3.43), physical DNA-mass dilutions of 100%, 75%, 50%, 20%, 10%, and 5% correspond to 100.0%, 66.3%, 39.6%, 14.1%, 6.8%, and 3.3% cellular purity. Never report DNA-mass percentages as cellular purities.
2. **Uniform 17.85 Mb grid vs. full-50GB SEQC2 archive:** Fresh 30X runs sampled 357 uniform 50 kb windows (17.85 Mb, 17,136 1 kb bins, 21,369 germline SNPs), gave PURPLE 4.4 full-genome 30X MuTect2 PASS VCFs (101,493, 92,497, 62,648, and 32,301 SNVs at 100%, 50%, 20%, and 10% DNA), and omitted GC or replication-timing correction in ASCAT 3.2.0. Official full-50GB-BAM SEQC2 archives independently confirm 20% to 5% WGD loss in ASCAT (2.61, 2.03, and 2.00), FACETS (2.05, 2.22, and 2.06), and HATCHet (4.12, 2.01, and 1.99). Always distinguish ASCAT's 10% grid jump (4.79) from its full-50GB diploid collapse (2.03), and disclose FACETS 0.6.2 20% default (0.28 purity, 2.63 ploidy, WGD yes) alongside autosomes-only (0.32 purity, 2.30 ploidy, WGD no), excluding haploid normal arms (0.21 purity, 2.82 ploidy), and full-50GB SEQC2 (2.05 ploidy, WGD no).
3. **HCC1395BL baseline haploid losses:** HCC1395BL carries baseline haploid losses on chr6p (0.529), chr16q (0.517), and chrX (0.513) (der(6;16)(q10;p10) and -X, Fang et al., 2021), causing male sex inference in PURPLE 4.4. Excluding all three arms reproduces ASCAT's 20% and 10% collapse (1.00 purity and 2.31 ploidy; 1.00 purity and 4.80 ploidy) and FACETS's 20% purity inflation (0.21 vs. 0.141 cellular truth).
4. **Fixed audit margins, single-cluster PyClone-VI panels, idealized models, and illustrative assay costs:** Segment and VCF audits use fixed `vaf_margin` at 0.02 (180 of 256 at 100% pure reflects 30X jitter around m/CN, not subclonality; 6 of 6 independent focal clonal LOH loci across 5 genes lock unique multiplicity at 100% pure, and *PTEN* chr10:87888228 clonal LOH is distinct from chr10:87928739 in the driver CCF panel). Single-sample 20% and 10% PyClone-VI 0.2.0 runs collapse clonal-enriched 20%-PASS panels into one cluster (k = 1, where mean equals max abs. delta CCF). Keep the monoclonal 2-clone mixture and stylized 3-clone WGD history labeled as idealized integer-CN models distinct from raw 30X pileups, and state that assay costs and channel accuracies (95% FISH, 85% long-read) are illustrative menu parameters.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/
- **Lixiviant Platform & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** ASCAT 3.2.0 (https://github.com/VanLoo-lab/ascat), FACETS 0.6.2 and snp-pileup 0.6.2 (https://github.com/mskcc/facets), HMFTools AMBER 4.3 / COBALT 3.0 / PURPLE 4.4 (https://github.com/hartwigmedical/hmftools), PyClone-VI 0.2.0 (https://github.com/Roth-Lab/pyclone-vi), SAMtools 1.25 (https://github.com/samtools/samtools), BCFtools 1.25 (https://github.com/samtools/bcftools)
- **Primary Dataset & License:** FDA SEQC2 HCC1395/HCC1395BL 30X titration and v1.2.1 callset (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/, DOIs https://doi.org/10.1038/s41587-021-00993-6 and https://doi.org/10.1186/s13059-024-03294-8, Public Domain / Consented NIST-FDA Reference Cell Line https://www.ncbi.nlm.nih.gov/home/about/policies/)
