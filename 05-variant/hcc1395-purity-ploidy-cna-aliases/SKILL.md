---
name: hcc1395-purity-ploidy-cna-aliases
description: >-
  Reproducible skill for auditing bulk WGS tumor purity-ploidy divergence,
  WGD collapse, downstream PyClone-VI clonal flips, multiplicity aliasing,
  and orthogonal assay selection on SEQC2 HCC1395/HCC1395BL using ASCAT,
  FACETS, PURPLE, PyClone-VI, and live Lixiviant variant workflows.
---

# Skill: Auditing Bulk WGS Purity-Ploidy and Copy-Number Aliasing

Apply this decision procedure whenever a bulk tumor whole-genome sequencing (WGS) pipeline estimates purity below 25% cellularity, reports an unexpected loss or gain of whole-genome duplication (WGD), or feeds copy-number calls into downstream subclonal cancer cell fraction (CCF) clustering.

## Step-by-Step Decision Procedure

1. **Convert physical DNA fractions to cellular purity before judging caller accuracy:** For any polyploid tumor of autosomal ploidy Psi, compute cellular purity as `2*f_DNA / (2*f_DNA + Psi*(1 - f_DNA))`. On hypertriploid HCC1395 (consensus ploidy 3.05, karyotype range 2.78 to 3.43), DNA-mass dilutions of 100%, 75%, 50%, 20%, 10%, and 5% correspond to 100.0%, 66.3%, 39.6%, 14.1%, 6.8%, and 3.3% cellular purity.
2. **Check matched-normal karyotype arms before blaming caller defaults:** Audit germline reference depth ratios across chromosomal arms. On HCC1395BL, baseline haploid losses on chr6p (0.529), chr16q (0.517), and chrX (0.513) (der(6;16)(q10;p10) and -X) cause male sex inference in PURPLE 4.4, yet excluding all three arms still reproduces ASCAT 3.2.0's 20% and 10% failure (1.00 purity and 2.31 ploidy; 1.00 purity and 4.80 ploidy) and FACETS 0.6.2's 20% inflation (0.21 vs. 0.141 cellular truth).
3. **Compare point callers against full candidate purity-ploidy envelopes:** Do not accept a single high-goodness-of-fit solution at low cellular purity. On our 17.85 Mb grid, PURPLE 4.4 received full-genome 30X MuTect2 PASS VCFs (101,493, 92,497, 62,648, and 32,301 SNVs at 100%, 50%, 20%, and 10% DNA) and returned 0.16 purity and 3.10 ploidy (candidate range 0.15 to 0.27) at 20% DNA before losing WGD at 10% DNA (0.15 purity, 1.84 ploidy), while ASCAT 3.2.0 (no GC or replication-timing correction) reported 1.00 purity and 2.32 ploidy (91.3% fit, WGD lost) at 20% DNA and jumped to 4.79 ploidy at 10% DNA (vs. collapsing to 2.03 diploid on full 50 GB SEQC2). That 20% switch flipped 500 of 500 PyClone-VI 0.2.0 clonal calls (*TP53* p.R175H CCF 0.999 to 0.282 across beta-binomial and binomial densities on single-cluster k = 1 panels). Always compare FACETS 0.6.2 default (0.28 purity, 2.63 ploidy), autosomes-only (0.32 purity, 2.30 ploidy, WGD lost), excluding haploid normal arms (0.21 purity, 2.82 ploidy), and full-50GB SEQC2 archives (ASCAT 2.61, 2.03, 2.00; FACETS 2.05, 2.22, 2.06; HATCHet 4.12, 2.01, 1.99 from 20% to 5% DNA).
4. **Quantify SNV multiplicity and longitudinal CCF ambiguity with `variant.analyze_tumor_cna`:** Submit candidate purity envelopes and allele counts to `variant.analyze_tumor_cna` (https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/) with explicit denominators and fixed `vaf_margin` (at 0.02, 180 of 256 at 100% pure reflects 30X sampling jitter around m/CN rather than subclonality, while 6 of 6 independent focal clonal LOH loci across 5 genes lock unique multiplicity). On longitudinal paired samples, test whether orthogonal purity anchoring (0.38 to 0.43 and 0.13 to 0.17) rules out false contractions on homogeneous LOH pools: the deduplicated 4-locus CN=(2,0) pool (48/116 to 20/105 reads) tightens from [-0.8732, +0.5791] to [-0.2541, +0.2365] and excludes -50%, whereas single-locus 30X *TP53* p.R175H stays [-0.5154, +0.4494]. Keep raw 30X pileup runs distinct from idealized karyotype-anchored integer-CN models (8 strict monoclonal shared-trunk models spanning a 2.00x purity shift and 2.67x *BRCA2* share swing; stylized 3-clone WGD 180 vs. 180 and 100 vs. 100 ties at low purity vs. 0 vs. 1 at high purity).
5. **Select minimum-cost orthogonal follow-up assays with `variant.design_distinguishing_assay`:** Pass the unresolved hypothesis branches and your lab's assay cost and accuracy menu into `variant.design_distinguishing_assay` (https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/). Under illustrative menu parameters (95% FISH ploidy at cost 1, 85% phased long-read linkage at cost 2, scDNA at cost 5), repeated 3x 120X bulk short-read WGS (cost 12) stays tied at 0.50000 minimax error, whereas FISH ploidy (1x error 0.05000, 3x error 0.00725) plus phased long reads resolves both WGD and *BRCA2* multiplicity at total cost 3.
6. **Verify locally before publishing:** Run `python3 -B verify_hcc1395_aliases.py` inside the companion directory to verify every SHA-256 digest, focal-gene CN schema, deduplicated LOH pool bound, idealized bulk-mixture equation, assay minimax error rate, and Crossref citation record.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/
- **Lixiviant Platform & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** ASCAT 3.2.0 (https://github.com/VanLoo-lab/ascat), FACETS 0.6.2 and snp-pileup 0.6.2 (https://github.com/mskcc/facets), HMFTools AMBER 4.3 / COBALT 3.0 / PURPLE 4.4 (https://github.com/hartwigmedical/hmftools), PyClone-VI 0.2.0 (https://github.com/Roth-Lab/pyclone-vi), SAMtools 1.25 (https://github.com/samtools/samtools), BCFtools 1.25 (https://github.com/samtools/bcftools)
- **Primary Dataset & License:** FDA SEQC2 HCC1395/HCC1395BL 30X titration and v1.2.1 callset (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/, DOIs https://doi.org/10.1038/s41587-021-00993-6 and https://doi.org/10.1186/s13059-024-03294-8, Public Domain / Consented NIST-FDA Reference Cell Line https://www.ncbi.nlm.nih.gov/home/about/policies/)
