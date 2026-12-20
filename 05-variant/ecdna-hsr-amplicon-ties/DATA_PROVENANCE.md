# Data Provenance & Licensing: Circular ecDNA vs. Chromosomal HSR Amplicon Ties

All genomic breakpoint graphs and cycle decompositions analyzed in this study are public, open-license ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) records distributed via [`AmpliconRepository.org`](https://ampliconrepository.org/) ([Luebeck et al., *Nature Methods* 2026](https://doi.org/10.1038/s41592-026-03264-x)). No proprietary, restricted-access, or non-commercial (`NC`) datasets were used.

## Upstream `AmpliconRepository.org` Archives

| Project Name | Repository ID & Version | Reference Genome | Tooling in Archive | NCBI BioProject | License | Archive SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `COLO320 DM & HSR hg38` | [`6af24d06ae2ff813c362ae2c`](https://ampliconrepository.org/project/6af24d06ae2ff813c362ae2c) (v3) | GRCh38 | AmpliconArchitect `1.3.r5` / AmpliconClassifier `2.0.1` | [`PRJNA506071`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA506071) (Illumina WGS) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | `1a1e285f73ec28a2d2bc42f62193b5a237d66931ac5b0b0b614b4664938ece27` |
| `CoRAL cell lines` | [`6af2505dcc6137830562b20e`](https://ampliconrepository.org/project/6af2505dcc6137830562b20e) (v2) | GRCh38 | CoRAL `2.2.0` / AmpliconClassifier `2.0.1` | [`PRJNA1110283`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1110283) (ONT WGS; plus `PRJNA670737`, `PRJNA622577`, `PRJNA506071`) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | `12de4cf14a99b2190688dd7067e757c8a6279514eb9ba977dca6b50a83849d49` |
| `GBM39` (AmpliconArchitect) | [`6af25db03dbb2718e0630ffa`](https://ampliconrepository.org/project/6af25db03dbb2718e0630ffa) (v4) | `hg19` | AmpliconArchitect `1.3.r2` / AmpliconClassifier `2.0.1` | [`PRJNA338012`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA338012) (Turner et al., 2017 Illumina WGS) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | `53939c490c12b1bd3c79ca67b09b0b81895dc04583af3118638f4b7e3b178670` |

## Verified NCBI Sequencing Accessions

Every SRA Experiment, BioSample, and Run accession below was verified directly against NCBI SRA records:

| Platform & BioProject | Cell Line | Known Cytogenetic Status (Metaphase FISH) | NCBI SRA Experiment | NCBI BioSample | NCBI SRA Run |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Illumina WGS (`PRJNA506071`, Wu et al. 2019) | `COLO320DM` | Circular `MYC` `ecDNA+` | `SRX5055021` | `SAMN10442472` | `SRR8236746` |
| Illumina WGS (`PRJNA506071`, Wu et al. 2019) | `COLO320HSR` | Chromosomal `MYC` HSR (`ecDNA-`) | `SRX5930165` | `SAMN11877743` | `SRR9157088` |
| Illumina WGS (`PRJNA506071`, Wu et al. 2019) | `GBM39` (`GBM39EC`) | Circular `EGFRvIII` `ecDNA+` | `SRX5055022` | `SAMN10442471` | `SRR8236745` |
| Illumina WGS (`PRJNA506071`, Wu et al. 2019) | `GBM39HSR` | Chromosomal `EGFRvIII` HSR (`ecDNA-`) | `SRX5930166` | `SAMN11877742` | `SRR9157087` |
| ONT WGS (`PRJNA1110283`, Zhu et al. 2024) | `GBM39EC` | Circular `EGFRvIII` `ecDNA+` | `SRX24523409` | `SAMN41342328` | `SRR28996236` |
| ONT WGS (`PRJNA1110283`, Zhu et al. 2024) | `GBM39HSR` | Chromosomal `EGFRvIII` HSR (`ecDNA-`) | `SRX24523410` | `SAMN41342329` | `SRR28996235` |
| ONT WGS (`PRJNA1110283`, Zhu et al. 2024) | `PC3DM_mono` | Circular `MYC` `ecDNA+` | `SRX24523414` | `SAMN41342324` | `SRR28996231` |
| ONT WGS (`PRJNA1110283`, Zhu et al. 2024) | `PC3HSR_mono` | Chromosomal `MYC` HSR (`ecDNA-`) | `SRX24523416` | `SAMN41342325` | `SRR28996229` |
| ONT WGS (`PRJNA1110283`, Zhu et al. 2024) | `COLO320HSR` | Chromosomal `MYC` HSR (`ecDNA-`) | `SRX24523418` | `SAMN41342327` | `SRR28996227` |
| Illumina WGS (`PRJNA338012`, Turner et al. 2017) | `GBM39` (`hg19` FF4 naive) | Circular `EGFRvIII` `ecDNA+` (`hg19` positive control) | `PRJNA338012` | `Turner2017_GBM39_FF4_naive` | NA |

**Upstream metadata note:** The upstream description text on `AmpliconRepository.org` project `6af24d06ae2ff813c362ae2c` lists `SRX5930166`; direct lookup in NCBI SRA confirms `SRX5930166` (`SAMN11877742`) is `GBM39HSR`, while `COLO320HSR` is `SRX5930165` (`SAMN11877743`). Similarly, `6af25db03dbb2718e0630ffa` v4 (`GBM39`) is aligned to `hg19` from Turner et al. (2017, `PRJNA338012`), distinct from the GRCh38 `PRJNA1110283` ONT records in `CoRAL cell lines`.

## Frozen Public Input Files (`inputs/`)

All 24 frozen `*_graph.txt` and `*_cycles.txt` files in `inputs/` are byte-identical extracts from the three `CC BY 4.0` `AmpliconRepository.org` archives above. Complete per-file SHA-256 digests, sample metadata, and URLs are stored in `inputs/MANIFEST_PUBLIC_SOURCES.tsv` and checked automatically by `verify_ecdna_hsr_tie.py`. Checksums of all companion tables and scripts are recorded in `sha256_manifest.json`.

## Crossref-Verified Literature References

1. Turner K. M. et al. Extrachromosomal oncogene amplification drives tumour evolution and genetic heterogeneity. *Nature* **543**, 122–125 (2017). https://doi.org/10.1038/nature21356
2. Deshpande V. et al. Exploring the landscape of focal amplifications in cancer using AmpliconArchitect. *Nature Communications* **10**, 392 (2019). https://doi.org/10.1038/s41467-018-08200-y
3. Wu S. et al. Circular ecDNA promotes accessible chromatin and high oncogene expression. *Nature* **575**, 699–703 (2019). https://doi.org/10.1038/s41586-019-1763-5
4. Luebeck J. et al. AmpliconReconstructor integrates NGS and optical mapping to resolve the complex structures of focal amplifications. *Nature Communications* **11**, 4374 (2020). https://doi.org/10.1038/s41467-020-18099-z
5. Hung K. L. et al. ecDNA hubs drive cooperative intermolecular oncogene expression. *Nature* **600**, 731–736 (2021). https://doi.org/10.1038/s41586-021-04116-8
6. Hung K. L. et al. Targeted profiling of human extrachromosomal DNA by CRISPR-CATCH. *Nature Genetics* **54**, 1746–1754 (2022). https://doi.org/10.1038/s41588-022-01190-0
7. Zhu K. et al. CoRAL accurately resolves extrachromosomal DNA genome structures with long-read sequencing. *Genome Research* **34**, 1344–1354 (2024). https://doi.org/10.1101/gr.279131.124
8. Giurgiu M. et al. Reconstructing extrachromosomal DNA structural heterogeneity from long-read sequencing data using Decoil. *Genome Research* **34**, 1355–1364 (2024). https://doi.org/10.1101/gr.279123.124
9. Tang J. et al. Enhancing transcription–replication conflict targets ecDNA-positive cancers. *Nature* **635**, 210–218 (2024). https://doi.org/10.1038/s41586-024-07802-5
10. Weiser N. E., Watkins T. B. K., Chang H. Y., & Mischel P. S. A Guide to Extrachromosomal DNA: Cancer's Dynamic Circular Genome. *Cancer Discovery* **15**(6), 1105–1114 (2025). https://doi.org/10.1158/2159-8290.cd-25-0230
11. Luebeck J. et al. AmpliconSuite: an end-to-end workflow for analyzing focal amplifications in cancer genomes. *Nature Methods* **23**, 2141–2146 (2026). https://doi.org/10.1038/s41592-026-03264-x

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `AmpliconClassifier` v2.0.1 (`https://github.com/AmpliconSuite/AmpliconClassifier`), `AmpliconArchitect` v1.6.r2 / archive 1.3.r5 & 1.3.r2 (`https://github.com/AmpliconSuite/AmpliconArchitect`), `AmpliconSuite-pipeline` v1.6.2 (`https://github.com/AmpliconSuite/AmpliconSuite-pipeline`), `CoRAL` v3.1.1 / archive 2.2.0 (`https://github.com/AmpliconSuite/CoRAL`), `Decoil` 2.0.2 (`https://pypi.org/project/decoil/`), `CReSIL` v1.2.0 (`https://github.com/visanuwan/cresil`)
- **Primary Dataset & License:** Turner et al. (*Nature*, 2017, `PRJNA338012`, DOI `https://doi.org/10.1038/nature21356`), Wu et al. (*Nature*, 2019, `PRJNA506071`, DOI `https://doi.org/10.1038/s41586-019-1763-5`), Zhu et al. (*Genome Research*, 2024, `PRJNA1110283`, DOI `https://doi.org/10.1101/gr.279131.124`), Luebeck et al. (*Nature Methods*, 2026, `AmpliconRepository.org` `6af24d06ae2ff813c362ae2c`, `6af2505dcc6137830562b20e`, `6af25db03dbb2718e0630ffa`, DOI `https://doi.org/10.1038/s41592-026-03264-x`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
