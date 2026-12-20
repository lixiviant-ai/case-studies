# Data Provenance & License Ledger (`airway-paired-donors`)

## Primary Dataset (`GSE52778` / Bioconductor `airway`)

- **Primary Publication:** Himes, B. E., Jiang, X., Wagner, P., Hu, R., Wang, Q., Klanderman, B., Whitaker, R. M., Duan, Q., Lasky-Su, J., Nikolos, C., Jester, W., Johnson, M., Panettieri, R. A., Tantisira, K. G., Weiss, S. T., & Lu, Q. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* **PLoS ONE**, 9(6), e99625.
- **DOI:** `https://doi.org/10.1371/journal.pone.0099625` (verified via Crossref API).
- **NCBI GEO / BioProject Accessions:** `GSE52778` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778`) · BioProject `PRJNA229998`.
- **Bioconductor Data Package:** `airway` (`https://bioconductor.org/packages/release/data/experiment/html/airway.html`; packaged by Michael I. Love; live release `1.34.0`).
- **Open Licenses:** Creative Commons Attribution 4.0 International (**CC BY 4.0**, `https://creativecommons.org/licenses/by/4.0/`, original *PLOS ONE* article and study) and **LGPL** (`https://www.gnu.org/licenses/lgpl-3.0.en.html`, Bioconductor `airway` experiment data package).
- **Redistribution Policy:** Full raw 16,139-gene GEO count tables (`counts.tsv`, `metadata.tsv`) are **not** redistributed in this repository. `baseline/run_airway_baselines.R` reconstructs both files deterministically from the official Bioconductor `airway` package and verifies dimensions (`63,677` raw features filtered via `rowSums(assay(airway) >= 10L) >= 4L` to `16,139` expressed genes across 8 paired libraries). Expected SHA-256 digests for reconstructed `counts.tsv` (`fbfdc13b2a17e16a33f152dcb1ac4ec4b384ad7359c7f3a9f9b8a65e4f5c9ff5`) and `metadata.tsv` (`3e8001298b2b9b0e47a35be885cb9efffc2fce37432244102ef3b822fabd1bec`) are recorded in `sha256_manifest.json`. Only compact four-gene spotlight count excerpts (`results/grem1_donors.csv` and `results/control_genes_donors.csv`) and sanitized statistical summaries are committed for instant `<1s` offline verification.

## Verified Sample Accession Mapping (8 Paired Libraries, 4 Donors)

| Sample ID (`SRR`) | Donor Line | Condition | GEO Sample (`GSM`) | SRA Experiment (`SRX`) | GEO Sample Title |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `SRR1039508` | `N61311` | `untrt` | `GSM1275862` | `SRX384345` | `N61311_untreated` |
| `SRR1039509` | `N61311` | `trt` | `GSM1275863` | `SRX384346` | `N61311_Dex` |
| `SRR1039512` | `N052611` | `untrt` | `GSM1275866` | `SRX384349` | `N052611_untreated` |
| `SRR1039513` | `N052611` | `trt` | `GSM1275867` | `SRX384350` | `N052611_Dex` |
| `SRR1039516` | `N080611` | `untrt` | `GSM1275870` | `SRX384353` | `N080611_untreated` |
| `SRR1039517` | `N080611` | `trt` | `GSM1275871` | `SRX384354` | `N080611_Dex` |
| `SRR1039520` | `N061011` | `untrt` | `GSM1275874` | `SRX384357` | `N061011_untreated` |
| `SRR1039521` | `N061011` | `trt` | `GSM1275875` | `SRX384358` | `N061011_Dex` |

## Upstream Baseline Software & Primary Citations

- **`DESeq2` `1.54.1`** (`R 4.6.2`, Bioconductor `3.24`; live patch `1.54.2`): Love, M. I., Huber, W., & Anders, S. (2014). *Genome Biology*, 15(12), 550. DOI `https://doi.org/10.1186/s13059-014-0550-8`. URL `https://bioconductor.org/packages/release/bioc/html/DESeq2.html`.
- **`PyDESeq2` `0.7.0`** (`Python 3.13.5`, PyPI latest): Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023). *Bioinformatics*, 39(9), btad547. DOI `https://doi.org/10.1093/bioinformatics/btad547`. URL `https://pypi.org/project/pydeseq2/`.
- **`edgeR` `5.0.0`** (`R 4.6.2`, Bioconductor `3.24`; live patch `5.0.1`): Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). *Nucleic Acids Research*, 53(2), gkaf018. DOI `https://doi.org/10.1093/nar/gkaf018`; Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). *F1000Research*, 5, 1438. DOI `https://doi.org/10.12688/f1000research.8987.2`. URL `https://bioconductor.org/packages/release/bioc/html/edgeR.html`.
- **`limma` `4.0.0`** (`R 4.6.2`, Bioconductor `3.24`; live patch `4.0.1`): Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). *Genome Biology*, 15(2), R29. DOI `https://doi.org/10.1186/gb-2014-15-2-r29`; Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., & Smyth, G. K. (2015). *Nucleic Acids Research*, 43(7), e47. DOI `https://doi.org/10.1093/nar/gkv007`. URL `https://bioconductor.org/packages/release/bioc/html/limma.html`.
- **Multiple-Testing Reference:** Benjamini, Y., & Hochberg, Y. (1995). *Journal of the Royal Statistical Society Series B*, 57(1), 289–300. DOI `https://doi.org/10.1111/j.2517-6161.1995.tb02031.x`.

## Integrity Verification

All 13 companion data tables, baseline scripts, and Lixiviant workflow request templates carry SHA-256 digests in `sha256_manifest.json`, verified offline in under 1 second by `python verify_airway_paired_donors.py`.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/airway-paired-donors/
- **Lixiviant Workflows:**
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
- **Upstream Baseline Tools:** `DESeq2` v1.54.1 (`https://bioconductor.org/packages/release/bioc/html/DESeq2.html`), `PyDESeq2` v0.7.0 (`https://pypi.org/project/pydeseq2/`), `edgeR` v5.0.0 (`https://bioconductor.org/packages/release/bioc/html/edgeR.html`), `limma` v4.0.0 (`https://bioconductor.org/packages/release/bioc/html/limma.html`)
- **Primary Dataset & License:** Himes et al. (*PLOS ONE*, 2014), `GSE52778` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778`, Bioconductor `airway` `https://bioconductor.org/packages/release/data/experiment/html/airway.html`, DOI `https://doi.org/10.1371/journal.pone.0099625`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / LGPL `https://www.gnu.org/licenses/lgpl-3.0.en.html`)
