# Data Provenance and Checksums

Every public benchmark dataset, reference release, and pinned Biocontainer image used in this SEQC2 HCC1395/HCC1395BL purity-ploidy audit is openly accessible and independently verifiable from the upstream URLs and digests recorded below (see `results/upstream_versions.json` and `sha256_manifest.json` for machine-readable records). No raw BAM alignments or bulk VCF archives are redistributed in this companion repository.

## Primary Benchmark Dataset (FDA SEQC2 HCC1395 / HCC1395BL)

| Resource | Source URL / Accession | Scope & Notes | License |
| :--- | :--- | :--- | :--- |
| SEQC2 30X Physical Purity Titration BAMs (`SPP_GT_{0-1,1-0,3-1,1-1,1-4,1-9,1-19}_1`) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/SPP/30X/ | 7 BAMs spanning 0% normal (`0-1`) and 100%, 75%, 50%, 20%, 10%, 5% tumor DNA mass; sliced via BAI index across 357 uniform 50 kb windows (17.85 Mb, 17,136 1 kb bins, 21,369 germline SNPs) | Public Domain / Consented NIST-FDA Reference Cell Line (https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| SEQC2 30X Checksum Manifest | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/SPP/checksum_SPP_30X.txt | Upstream NCBI MD5 manifest verified on all 7 `.bam.bai` indices | Public Domain |
| SEQC2 High-Confidence Somatic SNV Callset (v1.2.1) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz | Truth somatic SNVs and `High-Confidence_Regions_v1.2.bed` (500 matched SNVs including 13 focal driver records; disambiguates *PTEN* chr10:87888228 clonal LOH vs. chr10:87928739) | Public Domain |
| SEQC2 30X MuTect2 Somatic VCFs (`SPP_GT_*_30X.bwa.muTect2.vcf.gz`) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SNVs/vcfs/SPP/ | Full-genome PASS somatic VCFs supplied to PURPLE 4.4 (101,493, 92,497, 62,648, and 32,301 SNVs at 100%, 50%, 20%, and 10% DNA) | Public Domain |
| SEQC2 Full-50GB CNV Benchmark Archive & CytoScanHD Reference | https://doi.org/10.1186/s13059-024-03294-8 | Independent full-50GB-BAM ASCAT, FACETS, and HATCHet dilution ploidy/WGD reference (Masood et al., 2024; karyotype reference Fang et al., 2021 https://doi.org/10.1038/s41587-021-00993-6 and Talsania et al., 2022 https://doi.org/10.1186/s13059-022-02816-6) | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) |

## Pinned Upstream Baseline Tools

| Tool | Version Run | Upstream Repository | Biocontainer Image |
| :--- | :--- | :--- | :--- |
| ASCAT | 3.2.0 | https://github.com/VanLoo-lab/ascat | `quay.io/biocontainers/ascat:3.2.0--r44hdfd78af_1` |
| FACETS | 0.6.2 | https://github.com/mskcc/facets | `quay.io/biocontainers/r-facets:0.6.2--r44h2761816_7` |
| snp-pileup | 0.6.2 | https://github.com/mskcc/facets | `quay.io/biocontainers/snp-pileup:0.6.2--h503566f_8` |
| HMFTools AMBER | 4.3 | https://github.com/hartwigmedical/hmftools | `quay.io/biocontainers/hmftools-amber:4.3--hdfd78af_1` |
| HMFTools COBALT | 3.0 | https://github.com/hartwigmedical/hmftools | `quay.io/biocontainers/hmftools-cobalt:3.0--hdfd78af_1` |
| HMFTools PURPLE | 4.4 | https://github.com/hartwigmedical/hmftools | `quay.io/biocontainers/hmftools-purple:4.4--hdfd78af_1` |
| PyClone-VI | 0.2.0 | https://github.com/Roth-Lab/pyclone-vi | `quay.io/biocontainers/pyclone-vi:0.2.0--pyhdfd78af_0` |
| SAMtools | 1.25 | https://github.com/samtools/samtools | `quay.io/biocontainers/samtools:1.25--h9dcdb79_0` |
| BCFtools | 1.25 | https://github.com/samtools/bcftools | `quay.io/biocontainers/bcftools:1.25--h118bc1c_1` |

## Sanitized Local Artifacts and Verification

All 15 primary literature DOIs, titles, print years, and author rosters are stored in `results/citations_verified.json`. Fresh ASCAT 3.2.0 grid runs omitted GC and replication-timing correction, and the monoclonal 2-clone bulk-mixture and stylized 3-clone WGD entries in `data/hcc1395_showcase_summary.json` are idealized integer-CN models distinct from raw SEQC2 30X pileups. All companion summary tables (`results/*.csv`, `results/*.json`, `data/hcc1395_showcase_summary.json`), figures, docs, `run_baselines.sh`, and `verify_hcc1395_aliases.py` are checksummed in `sha256_manifest.json` and verified by `python3 -B verify_hcc1395_aliases.py`. Deterministic figure exports and input-table digests are recorded in `figures/hcc1395-purity-ploidy-dilution-hero.json` and `figures/hcc1395-alias-longitudinal-assay-matrix.json`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/tumor-purity-ploidy-copy-number-vaf-ambiguity-hcc1395/
- **Lixiviant Platform & MCP:** https://lixiviant.ai/workflows and https://lixiviant.ai/mcp
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** ASCAT 3.2.0 (https://github.com/VanLoo-lab/ascat), FACETS 0.6.2 and snp-pileup 0.6.2 (https://github.com/mskcc/facets), HMFTools AMBER 4.3 / COBALT 3.0 / PURPLE 4.4 (https://github.com/hartwigmedical/hmftools), PyClone-VI 0.2.0 (https://github.com/Roth-Lab/pyclone-vi), SAMtools 1.25 (https://github.com/samtools/samtools), BCFtools 1.25 (https://github.com/samtools/bcftools)
- **Primary Dataset & License:** FDA SEQC2 HCC1395/HCC1395BL 30X titration and v1.2.1 callset (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/, DOIs https://doi.org/10.1038/s41587-021-00993-6 and https://doi.org/10.1186/s13059-024-03294-8, Public Domain / Consented NIST-FDA Reference Cell Line https://www.ncbi.nlm.nih.gov/home/about/policies/)
