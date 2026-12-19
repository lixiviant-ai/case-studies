# Data Provenance

All count matrices and sample annotations used in this study are open-license public RNA-seq benchmarks downloaded from their canonical upstream repositories and verified by SHA-256 checksum.

| Dataset | Accession / Package | Primary Citation | License | Source URL | SHA-256 (lowercase hex) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`airway`** (human airway smooth muscle, 4 paired donors, 8 libraries) | GEO `GSE52778`; Bioconductor `airway` 1.30.0 (Release 3.22) | Himes et al. (2014), *PLOS ONE* 9(6):e99625 (`10.1371/journal.pone.0099625`) | CC BY 4.0 (study) / LGPL (Bioconductor package) | `https://bioconductor.org/packages/3.22/data/experiment/src/contrib/airway_1.30.0.tar.gz` | `78f2179b25983313d5450876236f92b58c10d0845d62b7a832329e32c871cad1` |
| **`pasilla`** (*Drosophila* S2 cells, *pasilla* RNAi knockdown, 7 libraries) | GEO `GSE18508`; Bioconductor `pasilla` 1.38.0 (Release 3.22) | Brooks et al. (2011), *Genome Research* 21(2):193–202 (`10.1101/gr.108662.110`) | LGPL (Bioconductor package) / Open GEO | `https://bioconductor.org/packages/3.22/data/experiment/src/contrib/pasilla_1.38.0.tar.gz` | `93be1de35f1ae2415273eaa6f001006d40683435e491b23a62cb2071a6faae4c` |
| **`Bottomly`** (mouse striatum C57BL/6J vs. DBA/2J, 21 mice across 3 batches) | SRA `SRP004777`; ReCount count & phenotype tables | Bottomly et al. (2011), *PLOS ONE* 6(3):e17820 (`10.1371/journal.pone.0017820`) | CC BY 4.0 (study) / Open ReCount | `http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt`<br>`http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt` | Counts: `0a806262af4379fabde0819c80cedc367421b0da18afbdfa0ec0670cb81362e8`<br>Phenotype: `e740f7e06741cc79feb87d68a9d85e435c4ad89ef1ff02112c4f8b70aa9af6ad` |

## Software Baseline & Pre-Filtering Rules

- **Primary baseline:** `PyDESeq2` v0.7.0 (`pydeseq2==0.7.0`, MIT license; Muzellec et al., *Bioinformatics* 2023; maintained by `scverse`), executed on Python 3.13.5 with `NumPy` 2.5.5, `SciPy` 1.18.1, and `pandas` 3.1.2.
- **Legacy comparison note:** `PyDESeq2` v0.5.4 (Python 3.11) was also benchmarked on `airway` to confirm that `scverse/PyDESeq2` v0.6.0+ resolved the unpenalized MAP grid-search fallback (`SNX1`), while both the `1e-8` genewise boundary lock-in and bimodal adaptive Cauchy shrinkage local-mode traps persist in v0.7.0.
- **`airway` primary paired matrix (`16,139` genes):** Retained genes with at least 10 reads in at least 4 of the 8 libraries (`(counts >= 10).sum(axis=1) >= 4`), matching the Bioconductor `DESeq2` smallest-group-size pre-filter and our paired airway comparison against R `DESeq2` 1.52.0 and Lixiviant `expression.audit.bulk`. Design: `~ cell + dex` (`trt` vs. `untrt`, donor + treatment).
- **`pasilla` (`9,921` genes):** Standard total-count filter (`rowSums >= 10`), design `~ type + condition` (`treated` vs. `untreated`).
- **`Bottomly` (`11,870` genes):** Standard total-count filter (`rowSums >= 10`), design `~ experiment + strain` (`DBA/2J` vs. `C57BL/6J`).
- **No synthetic data:** Every count vector, size factor, dispersion curve, and posterior profile in `results/` comes directly from these three public experiments.
