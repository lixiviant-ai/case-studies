# Data Provenance & Licensing — Circular ecDNA vs. Chromosomal HSR Amplicon Ties

All genomic breakpoint graphs and cycle decompositions analyzed in this case study are public, open-license (`CC BY 4.0`) GRCh38 records distributed via `AmpliconRepository.org` (Luebeck et al., *Nature Methods* 2026). No proprietary, restricted-access, or non-commercial (`NC`) datasets were used.

## Upstream `AmpliconRepository.org` Projects

| Project Name | Repository ID | Reference Genome | Tooling | License | Archive SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `COLO320 DM & HSR hg38` | `6af24d06ae2ff813c362ae2c` | GRCh38 | AmpliconArchitect `1.3.r5` / AmpliconClassifier `2.0.1` | `CC BY 4.0` | `1a1e285f73ec28a2d2bc42f62193b5a237d66931ac5b0b0b614b4664938ece27` |
| `CoRAL cell lines` | `6af2505dcc6137830562b20e` | GRCh38 | CoRAL / AmpliconClassifier | `CC BY 4.0` | `12de4cf14a99b2190688dd7067e757c8a6279514eb9ba977dca6b50a83849d49` |
| `GBM39` (AmpliconArchitect) | `6af25db03dbb2718e0630ffa` | GRCh38 | AmpliconArchitect / AmpliconClassifier | `CC BY 4.0` | `53939c490c12b1bd3c79ca67b09b0b81895dc04583af3118638f4b7e3b178670` |

## Sequencing Accessions & Upstream Metadata Note

Raw short-read WGS data for the canonical isogenic sister pairs originate from NCBI BioProject `PRJNA506071` (Wu et al., *Nature* 2019, `doi:10.1038/s41586-019-1763-5`; Hung et al., *Nature* 2021; Zhu et al., *Genome Research* 2024):

| Cell Line | Known Cytogenetic Status (Metaphase DNA FISH) | NCBI SRA Experiment | NCBI BioSample |
| :--- | :--- | :--- | :--- |
| `COLO320DM` | Extrachromosomal circular `MYC` ecDNA+ | `SRX5055021` | `SAMN10442471` |
| `COLO320HSR` | Chromosomal `MYC` HSR (ecDNA-) | `SRX5930165` | `SAMN10442472` |
| `GBM39EC` (`GBM39`) | Extrachromosomal circular `EGFRvIII` ecDNA+ | `SRX5055022` | `SAMN10442473` |
| `GBM39HSR` | Chromosomal `EGFRvIII` HSR (ecDNA-) | `SRX5930166` | `SAMN10442474` |

**Metadata verification note:** The project description text on `AmpliconRepository` project `6af24d06ae2ff813c362ae2c` lists `SRX5055021` and `SRX5930166`; direct lookup in NCBI SRA confirms that `SRX5930166` (`SAMN10442474`) is `GBM39HSR` while `COLO320HSR` is `SRX5930165` (`SAMN10442472`). Both corrected accessions are recorded in `inputs/MANIFEST_PUBLIC_SOURCES.tsv`.

## Frozen Public Input Files (`inputs/`)

All 16 showcase `_graph.txt` and `_cycles.txt` files frozen in `inputs/` are byte-identical extracts from the downloaded `AmpliconRepository.org` archives across all three project IDs. Exact per-file SHA-256 checksums, project URLs, and licenses are listed in `inputs/MANIFEST_PUBLIC_SOURCES.tsv`.

## Key Literature References

1. Wu S. et al. Circular ecDNA promotes accessible chromatin and high oncogene expression. *Nature* **575**, 699–703 (2019). `doi:10.1038/s41586-019-1763-5`
2. Hung K. L. et al. ecDNA hubs drive cooperative intermolecular oncogene expression. *Nature* **600**, 731–736 (2021). `doi:10.1038/s41586-021-04116-8`
3. Hung K. L. et al. Targeted profiling of human extrachromosomal DNA by CRISPR-CATCH. *Nature Genetics* **54**, 1746–1754 (2022). `doi:10.1038/s41588-022-01190-0`
4. Zhu K. et al. CoRAL accurately resolves extrachromosomal DNA genome structures with long-read sequencing. *Genome Research* **34**, 1344–1354 (2024). `doi:10.1101/gr.279131.124`
5. Tang J. et al. Enhancing transcription–replication conflict targets ecDNA-positive cancers. *Nature* **635**, 210–218 (2024). `doi:10.1038/s41586-024-07802-5`
6. Weiser N. E., Watkins T. B. K., Chang H. Y., & Mischel P. S. A Guide to Extrachromosomal DNA: Cancer's Dynamic Circular Genome. *Cancer Discovery* **15**(6), 1105–1114 (2025).
7. Luebeck J. et al. AmpliconSuite and AmpliconRepository. *Nature Methods* **23**, 2141–2146 (2026).
