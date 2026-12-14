# Data Provenance & Licensing

No raw third-party patient sequencing tables are redistributed in this repository. All raw inputs are retrieved directly from their upstream open archives via `fetch_public_data.sh` with pinned SHA-256 verification.

## Primary Public Datasets (Commercial-Use Cleared)

| Dataset | Cohort & Description | Upstream Source | License | Download Date | Archive Size (bytes) | SHA-256 Checksum |
| --- | --- | --- | --- | --- | --- | --- |
| High-Grade Serous Ovarian Cancer (HGSOC) Multi-Region Benchmark (`p2`, `p3`, `p9`; 13 biopsies, 9,956 SNVs, allele-specific CNAs, single-cell ground truth, WGS & ultra-deep targeted sequencing) | Original biopsies from McPherson et al. (*Nature Genetics*, 2016); packaged benchmark with ground truth and tool outputs from Hurtado, Bouchard-Côté & Roth (*Bioinformatics*, 2025) | [Zenodo record 15065504](https://zenodo.org/records/15065504) (`HGSOC.tar.gz`) | **CC BY 4.0** (verified via Zenodo API) | 2026-12-14 | 13,783,530 | `9e6501fe01fffcfdbb851019c980ffbf9b4917065cd1918dcdfacc76b5002402` |
| Longitudinal Pediatric B-ALL Leukemia Cohort (14 patients, 2–5 longitudinal diagnosis/relapse draws per patient, PDX-validated ground-truth trees) | Original cohort from Waanders et al. (*Blood Cancer Discovery*, 2020); packaged multi-sample benchmark from Kulman, Kuang & Morris (*PLOS Computational Biology*, 2024) | [morrislab/orchard](https://github.com/morrislab/orchard) (`data/BALL.zip`) | **MIT License** (verified via GitHub repository license) | 2026-12-14 | 485,589 | `64a7845234398979a2f027329b4fed9f5923d7bdc8b2dd6b00a7e9836c2e99ed` |

## Excluded Sources

- **TRACERx lung cancer multi-region archive (Zenodo 7683605):** Explicitly excluded because its upstream license restricts use to non-commercial academic research.
- **Unlicensed third-party GitHub mirrors:** Excluded in favor of archives carrying explicit open licenses (`CC BY 4.0` and `MIT`).

## Citations

- McPherson, A., Roth, A., Laks, E., Masud, T., Bashashati, A., Zhang, A. W., Ha, G., Biele, J., Yap, D., Wan, A., Prentice, L. M., Khattra, J., Smith, M. A., Nielsen, C. B., Mullaly, S. C., Kalloger, S., Karnezis, A., Shumansky, K., Siu, C., Rosner, J., Chan, H. L., Ho, J., Melnyk, N., Senz, J., Yang, W., Moore, R., Mungall, A. J., Marra, M. A., Bouchard-Côté, A., Gilks, C. B., Huntsman, D. G., McAlpine, J. N., Aparicio, S., & Shah, S. P. (2016). Divergent modes of clonal spread and intraperitoneal mixing in high-grade serous ovarian cancer. *Nature Genetics*, 48(7), 758–767. https://doi.org/10.1038/ng.3573
- Hurtado, E., Bouchard-Côté, A., & Roth, A. (2025). PhyClone: accurate Bayesian reconstruction of cancer phylogenies from bulk sequencing. *Bioinformatics*, 41(7), btaf344. https://doi.org/10.1093/bioinformatics/btaf344
- Gillis, S., & Roth, A. (2020). PyClone-VI: scalable inference of clonal population structures using whole genome data. *BMC Bioinformatics*, 21(1), 571. https://doi.org/10.1186/s12859-020-03919-2
- Wintersinger, J. A., Dobson, S. M., Kulman, E., Stein, L. D., Dick, J. E., & Morris, Q. (2022). Reconstructing complex cancer evolutionary histories from multiple bulk DNA samples using Pairtree. *Blood Cancer Discovery*, 3(3), 208–219. https://doi.org/10.1158/2643-3230.BCD-21-0092
- Grigoriadis, K., Huebner, A., Bunkum, A., Colliver, E., Frankell, A. M., Hill, M. S., Thol, K., Birkbak, N. J., Swanton, C., Zaccaria, S., & McGranahan, N. (2024). CONIPHER: a computational framework for scalable phylogenetic reconstruction with error correction. *Nature Protocols*, 19(1), 159–183. https://doi.org/10.1038/s41596-023-00913-9
- Kulman, E., Kuang, R., & Morris, Q. (2024). Orchard: Building large cancer phylogenies using stochastic combinatorial search. *PLOS Computational Biology*, 20(12), e1012653. https://doi.org/10.1371/journal.pcbi.1012653
- Waanders, E., Gu, Z., Dobson, S. M., Antić, Ž., Crawford, J. C., Ma, X., Edmonson, M. N., Payne-Turner, D., van de Vorst, M., Jongmans, M. C. J., McGuire, I., Zhou, X., Wang, J., Shi, L., Pounds, S., Pei, D., Cheng, C., Song, G., Fan, Y., Shao, Y., Rusch, M., McCastlain, K., Yu, J., van Boxtel, R., Blokzijl, F., Iacobucci, I., Roberts, K. G., Wen, J., Wu, G., Ma, J., Easton, J., Neale, G., Olsen, S. R., Nichols, K. E., Pui, C.-H., Zhang, J., Evans, W. E., Relling, M. V., Yang, J. J., Thomas, P. G., Dick, J. E., Kuiper, R. P., & Mullighan, C. G. (2020). Mutational landscape and patterns of clonal evolution in relapsed pediatric acute lymphoblastic leukemia. *Blood Cancer Discovery*, 1(1), 96–111. https://doi.org/10.1158/0008-5472.BCD-19-0041
- Myers, M. A., Satas, G., & Raphael, B. J. (2019). CALDER: Inferring phylogenetic trees from longitudinal tumor samples. *Cell Systems*, 8(6), 514–522.e5. https://doi.org/10.1016/j.cels.2019.05.010

## License of Original Scripts and Summaries

All original scripts, summary tables, and documentation in this directory are released under the MIT License.
