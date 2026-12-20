# Data Provenance & Licensing

No raw third-party patient sequencing tables are redistributed in this repository. All raw inputs are retrieved directly from their upstream open archives via `fetch_public_data.sh` with pinned SHA-256 verification.

## Primary Public Datasets (Commercial-Use Cleared)

| Dataset | Cohort & Description | Upstream Source | License | Verified Date | Archive Size (bytes) | SHA-256 Checksum |
| --- | --- | --- | --- | --- | --- | --- |
| High-Grade Serous Ovarian Cancer (HGSOC) Multi-Region Benchmark (`p2`, `p3`, `p9`; 13 biopsies, 9,956 SNVs, allele-specific CNAs, single-cell ground truth, WGS & ultra-deep targeted sequencing) | Original biopsies from McPherson et al. (*Nature Genetics*, 2016); packaged benchmark with ground truth and tool outputs from Hurtado, Bouchard-Côté & Roth (*Bioinformatics*, 2025) | [Zenodo record 15065504](https://zenodo.org/records/15065504) (`HGSOC.tar.gz`, DOI [10.5281/zenodo.15065504](https://doi.org/10.5281/zenodo.15065504)) | [**CC BY 4.0**](https://creativecommons.org/licenses/by/4.0/) | 2026-12-20 | 13,783,530 | `9e6501fe01fffcfdbb851019c980ffbf9b4917065cd1918dcdfacc76b5002402` |
| Longitudinal Pediatric B-ALL Leukemia Cohort (14 patients, 2–5 longitudinal diagnosis/relapse draws per patient, PDX-validated ground-truth trees) | Original cohort from Waanders et al. (*Blood Cancer Discovery*, 2020); packaged multi-sample benchmark from Kulman, Kuang & Morris (*PLOS Computational Biology*, 2024) | [`morrislab/orchard`](https://github.com/morrislab/orchard) (`data/BALL.zip`) | [**MIT License**](https://opensource.org/license/mit) | 2026-12-20 | 485,589 | `64a7845234398979a2f027329b4fed9f5923d7bdc8b2dd6b00a7e9836c2e99ed` |

## Upstream Baseline Tool Versions

| Tool | Verified Release / Commit | Official Repository |
| --- | --- | --- |
| `PyClone-VI` | `0.2.0` | https://github.com/Roth-Lab/pyclone-vi |
| `PhyClone` | `0.8.0` | https://github.com/Roth-Lab/PhyClone |
| `CONIPHER` | `v2.2.0` | https://github.com/McGranahanLab/CONIPHER |
| `Pairtree` | `v1.0.1` | https://github.com/morrislab/pairtree |
| `Orchard` | `main` (`5d19f32`) | https://github.com/morrislab/orchard |
| `CALDER` | `v0.11` | https://github.com/raphael-group/calder |
| `Sequenza` | `3.0.0` | https://cran.r-project.org/package=sequenza |

## Excluded Sources

- **TRACERx lung cancer multi-region archive (Zenodo 7683605):** Explicitly excluded because its upstream license restricts use to non-commercial academic research.
- **Unlicensed third-party GitHub mirrors:** Excluded in favor of archives carrying explicit open licenses (`CC BY 4.0` and `MIT`).

## Citations (Crossref-Verified DOIs)

- McPherson, A., Roth, A., Laks, E., Masud, T., et al. (2016). Divergent modes of clonal spread and intraperitoneal mixing in high-grade serous ovarian cancer. *Nature Genetics*, 48(7), 758–767. https://doi.org/10.1038/ng.3573
- Hurtado, E., Bouchard-Côté, A., & Roth, A. (2025). PhyClone: accurate Bayesian reconstruction of cancer phylogenies from bulk sequencing. *Bioinformatics*, 41(7), btaf344. https://doi.org/10.1093/bioinformatics/btaf344
- Gillis, S., & Roth, A. (2020). PyClone-VI: scalable inference of clonal population structures using whole genome data. *BMC Bioinformatics*, 21(1), 571. https://doi.org/10.1186/s12859-020-03919-2
- Wintersinger, J. A., Dobson, S. M., Kulman, E., Stein, L. D., Dick, J. E., & Morris, Q. (2022). Reconstructing complex cancer evolutionary histories from multiple bulk DNA samples using Pairtree. *Blood Cancer Discovery*, 3(3), 208–219. https://doi.org/10.1158/2643-3230.bcd-21-0092
- Grigoriadis, K., Huebner, A., Bunkum, A., Colliver, E., et al. (2024). CONIPHER: a computational framework for scalable phylogenetic reconstruction with error correction. *Nature Protocols*, 19(1), 159–183. https://doi.org/10.1038/s41596-023-00913-9
- Kulman, E., Kuang, R., & Morris, Q. (2024). Orchard: Building large cancer phylogenies using stochastic combinatorial search. *PLOS Computational Biology*, 20(12), e1012653. https://doi.org/10.1371/journal.pcbi.1012653
- Waanders, E., Gu, Z., Dobson, S. M., Antić, Ž., et al. (2020). Mutational landscape and patterns of clonal evolution in relapsed pediatric acute lymphoblastic leukemia. *Blood Cancer Discovery*, 1(1), 96–111. https://doi.org/10.1158/0008-5472.bcd-19-0041
- Myers, M. A., Satas, G., & Raphael, B. J. (2019). CALDER: Inferring phylogenetic trees from longitudinal tumor samples. *Cell Systems*, 8(6), 514–522.e5. https://doi.org/10.1016/j.cels.2019.05.010
- Favero, F., Joshi, T., Marquard, A. M., Birkbak, N. J., et al. (2015). Sequenza: allele-specific copy number and mutation profiles from tumor sequencing data. *Annals of Oncology*, 26(1), 64–70. https://doi.org/10.1093/annonc/mdu479

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `PyClone-VI` v0.2.0 (`https://github.com/Roth-Lab/pyclone-vi`), `PhyClone` v0.8.0 (`https://github.com/Roth-Lab/PhyClone`), `CONIPHER` v2.2.0 (`https://github.com/McGranahanLab/CONIPHER`), `Pairtree` v1.0.1 (`https://github.com/morrislab/pairtree`), `Orchard` `main 5d19f32` (`https://github.com/morrislab/orchard`), `CALDER` v0.11 (`https://github.com/raphael-group/calder`), `Sequenza` 3.0.0 (`https://cran.r-project.org/package=sequenza`)
- **Primary Datasets & Licenses:** McPherson et al. (2016) / Hurtado et al. (2025), `Zenodo: 15065504` (`https://zenodo.org/records/15065504`, DOI `https://doi.org/10.5281/zenodo.15065504`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`); Waanders et al. (2020) / Kulman et al. (2024), `morrislab/orchard` `BALL.zip` (`https://github.com/morrislab/orchard`, DOI `https://doi.org/10.1371/journal.pcbi.1012653`, `MIT` `https://opensource.org/license/mit`)

## License of Original Scripts and Summaries

All original scripts, summary tables, and documentation in this directory are released under the MIT License.
