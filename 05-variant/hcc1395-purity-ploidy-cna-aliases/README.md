# SEQC2 HCC1395 Tumor Purity, Ploidy, and Copy-Number Aliasing Audit

This companion repository holds the sanitized summary tables, pinned baseline reproduction commands, deterministic dark-plate figures, and standalone zero-dependency verification script for the Lixiviant analysis of bulk whole-genome sequencing (WGS) purity-ploidy collapse and clonal-fraction flips on the FDA Sequencing Quality Control Phase 2 (SEQC2) HCC1395/HCC1395BL physical dilution series.

## Quick Verification (Under 1 s, Python 3 Standard Library Only)

```bash
python3 -B verify_hcc1395_aliases.py
```

The verifier validates all SHA-256 digests, checks DNA-mass-to-cellular-purity conversion physics for ploidy 3.05, and confirms all six physical dilutions across ASCAT 3.2.0, FACETS 0.6.2, and PURPLE 4.4. It checks PyClone-VI 0.2.0 clonal flips (500 of 500 at 20% tumor DNA and 242 of 242 at 10% tumor DNA under both beta-binomial and binomial densities) and recomputes the deduplicated homogeneous CN=(2,0) four-locus clonal loss of heterozygosity (LOH) pool (48/116 reads at 50% to 20/105 reads at 20%) with its 95% Wilson bounds. It also verifies the four canonical idealized monoclonal shared-trunk bulk-mixture explanations (2.00x purity shift from 0.14 to 0.28 and 2.67x *BRCA2* share swing from 31.25% to 83.33%) alongside the stylized 3-clone whole-genome duplication (WGD) tree counts (180 vs. 180 on bifurcating trees and 100 vs. 100 on the star tree at low purity; 0 vs. 1 at high purity). Finally, it checks assay worst-case (minimax) classification error rates (0.50000 for 3x 120X short-read WGS vs. 0.00725 for 3x FISH ploidy probes) and all 15 Crossref citation records.

## Key Empirical Findings

| Benchmark slice | Baseline caller behavior | Live Lixiviant workflow decision |
| :--- | :--- | :--- |
| 20% tumor DNA (14.1% cellular purity, ploidy 3.05) | ASCAT 3.2.0 picks 1.00 purity and 2.32 ploidy (91.3% fit, WGD lost); FACETS 0.6.2 reports 0.28 purity and 2.63 ploidy by default (0.32 purity and 2.30 ploidy WGD lost on autosomes; 0.21 purity and 2.82 ploidy excluding haploid normal arms; 2.05 ploidy WGD lost on full 50 GB SEQC2); PURPLE 4.4 reports 0.16 purity and 3.10 ploidy across candidate range 0.15-0.27 | `variant.analyze_tumor_cna` flags 245 of 256 (95.7%) aliased SNVs on PURPLE's range and 256 of 256 (100.0%) across callers |
| 10% tumor DNA (6.8% cellular purity) | PURPLE 4.4 loses WGD (0.15 purity, 1.84 ploidy); FACETS 0.6.2 returns diploid NA (2.00 ploidy); ASCAT 3.2.0 jumps to 1.00 purity and 4.79 ploidy on the grid while collapsing to 2.03 diploid on full 50 GB (HATCHet collapses to 2.01) | Flags 205 of 242 (84.7%) aliased SNVs under PURPLE's 0.12-0.27 candidate band and the 0.06-0.27 true-inclusive band, preserving WGD ambiguity where point callers return diploid |
| PyClone-VI 0.2.0 clonal calls (CCF >= 0.90) | PURPLE vs. ASCAT flips 500 of 500 (100.0%, mean and max abs. delta CCF 0.717, *TP53* p.R175H 0.999 to 0.282) at 20% DNA and 242 of 242 (100.0%, 0.850) at 10% DNA under both densities | Separates steady biology from purity drift via anchored paired-CCF intervals |
| Real 30X paired 50%-to-20% CN=(2,0) 4-locus LOH pool (48/116 to 20/105 reads) | Unanchored cross-caller purity envelope admits a false -50% contraction ([-0.8732, +0.5791]) | Orthogonal anchoring tightens delta CCF to [-0.2541, +0.2365], excluding -50% (*TP53* 100% null self-control, 22/22 vs. 22/22 reads: [-0.1487, +0.1487]) |
| Idealized 3-sample monoclonal bulk alias & follow-up assay menu | 8 strict shared-trunk explanations (*TP53* >= 1 and *CHEK2* >= 1 in all clones) match identical depth, BAF, and phasing (2.00x purity shift; 2.67x *BRCA2* share swing); 3x 120X short-read WGS stays at 0.50000 minimax error (cost 12) | `variant.design_distinguishing_assay` selects FISH ploidy (cost 1, 3x error 0.00725) plus phased long-read linkage (cost 2, total 3 vs. scDNA 5) |

## Immutable Scope Caveats

1. **Uniform grid vs. full-50GB SEQC2 archives:** Fresh 30X runs sampled 357 uniform 50 kb windows (17.85 Mb, 17,136 1 kb bins, 21,369 germline SNPs), supplied full-genome 30X MuTect2 PASS VCFs to PURPLE 4.4 (101,493, 92,497, 62,648, and 32,301 SNVs at 100%, 50%, 20%, and 10% DNA), and omitted GC or replication-timing correction in ASCAT 3.2.0. Official full-50GB-BAM SEQC2 archives independently confirm 20% to 5% WGD collapse in ASCAT (2.61, 2.03, and 2.00), FACETS (2.05, 2.22, and 2.06), and HATCHet (4.12, 2.01, and 1.99), whereas ASCAT's 10% grid jump to 4.79 ploidy contrasts with its full-50GB diploid collapse (2.03).
2. **HCC1395BL matched-normal baseline losses:** HCC1395BL carries haploid losses on chr6p (0.529), chr16q (0.517), and chrX (0.513) (der(6;16)(q10;p10) and -X, Fang et al., 2021), which trigger male sex inference in PURPLE 4.4. Sensitivity runs excluding all three arms reproduce ASCAT's 20% and 10% failure (1.00 purity and 2.31 ploidy; 1.00 purity and 4.80 ploidy) and FACETS's 20% purity inflation (0.21 vs. 0.141 cellular truth).
3. **Margins, single-cluster dilutions, idealized models, and illustrative assay costs:** Segment and VCF audits use fixed `vaf_margin` at 0.02 (180 of 256 subclonal-labeled calls at 100% pure reflect 30X binomial jitter around m/CN, not biological subclonality, while 6 of 6 independent focal clonal LOH loci across 5 genes spanning 7 SNV records lock unique multiplicity at 100% pure). Single-sample 20% and 10% PyClone-VI panels are clonal-enriched 20%-PASS sets collapsing into one cluster (k = 1, so mean equals max abs. delta CCF). The monoclonal 2-clone three-sample alias and stylized 3-clone WGD history audit are idealized integer-CN models anchored to HCC1395's karyotype rather than noisy 30X pileups. Assay costs and channel accuracies (95% FISH, 85% long-read) are declared illustrative menu parameters.
4. **Focal locus disambiguation:** SEQC2 v1.2.1 includes two distinct high-confidence *PTEN* somatic SNVs (chr10:87888228 C>T clonal LOH at truth VAF 0.999 and chr10:87928739 C>G at truth VAF 0.517, the latter included in `focal_driver_pyclone_ccf`). The deduplicated CN=(2,0) four-locus LOH pool (48/116 to 20/105 reads; CN=(3,0) two-locus pool 29/65 to 9/54 reads) excludes adjacent dinucleotide record chr5:112722110 next to chr5:112722111 in *APC*.

## Repository Layout

- `verify_hcc1395_aliases.py`: Standalone Python 3 stdlib verifier (runs in under 1 s, exit code 0).
- `run_baselines.sh`: Reproducible pinned container commands for SAMtools 1.25, BCFtools 1.25, snp-pileup 0.6.2, FACETS 0.6.2, ASCAT 3.2.0, HMFTools AMBER 4.3 / COBALT 3.0 / PURPLE 4.4, and PyClone-VI 0.2.0.
- `data/hcc1395_showcase_summary.json`: Sanitized karyotype reference, matched-normal arm audit, unified 15-gene copy-number table across dilutions, 13-record focal-driver PyClone-VI CCF table, 4 canonical idealized monoclonal shared-trunk explanations, and stylized WGD tree counts.
- `results/*.csv` and `results/*.json`: Sanitized dilution comparison, full-50GB WGD concordance, PyClone-VI flips, live `variant.analyze_tumor_cna` audits, longitudinal paired-CCF bounds, `variant.design_distinguishing_assay` outcomes, pinned tool versions, and 15 Crossref-verified citations.
- `figures/`: Deterministic `lixfig.py` rendering script (`render_figures.py`), dark-plate PNGs, path-outlined SVGs, JSON manifests (`audit == []`), and `README.md` with accessible alt-text.
- `sha256_manifest.json`: SHA-256 digests for all staged companion data, result tables, figures, docs, and scripts checked by `verify_hcc1395_aliases.py`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/
- **Lixiviant Platform & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** ASCAT 3.2.0 (https://github.com/VanLoo-lab/ascat), FACETS 0.6.2 and snp-pileup 0.6.2 (https://github.com/mskcc/facets), HMFTools AMBER 4.3 / COBALT 3.0 / PURPLE 4.4 (https://github.com/hartwigmedical/hmftools), PyClone-VI 0.2.0 (https://github.com/Roth-Lab/pyclone-vi), SAMtools 1.25 (https://github.com/samtools/samtools), BCFtools 1.25 (https://github.com/samtools/bcftools)
- **Primary Dataset & License:** FDA SEQC2 HCC1395/HCC1395BL 30X titration and v1.2.1 callset (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/, DOIs https://doi.org/10.1038/s41587-021-00993-6 and https://doi.org/10.1186/s13059-024-03294-8, Public Domain / Consented NIST-FDA Reference Cell Line https://www.ncbi.nlm.nih.gov/home/about/policies/)
