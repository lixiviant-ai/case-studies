# Data Provenance & Attribution

## Source Dataset

- **Dataset:** Mouse gastrulation erythroid lineage (`scvelo.datasets.gastrulation_erythroid()`, `erythroid_lineage.h5ad`)
- **Primary publication:** Blanca Pijuan-Sala, Jonathan A. Griffiths, Carolina Guibentif, Tom W. Hiscock, Wajid Jawaid, Fernando J. Calero-Nieto, Carla Mulas, Ximena Ibarra-Soria, Richard C. V. Tyser, Debbie Lee Lian Ho, Wolf Reik, Shankar Srinivas, Benjamin D. Simons, Jennifer Nichols, John C. Marioni & Berthold Göttgens, "A single-cell molecular map of mouse gastrulation and early organogenesis," *Nature* **566**(7745), 490–495 (2019). DOI: https://doi.org/10.1038/s41586-019-0933-9
- **MURK gene characterization & erythroid velocity analysis:** Melania Barile, Ivan Imaz-Rosshandler, Isabella Inzani, Shila Ghazanfar, Jennifer Nichols, John C. Marioni, Carolina Guibentif & Berthold Göttgens, "Coordinated changes in gene expression kinetics underlie both mouse and human erythroid maturation," *Genome Biology* **22**(1), 197 (2021). DOI: https://doi.org/10.1186/s13059-021-02414-y
- **Method baseline:** Volker Bergen, Marius Lange, Stefan Peidli, F. Alexander Wolf & Fabian J. Theis, "Generalizing RNA velocity to transient cell states through dynamical modeling," *Nature Biotechnology* **38**(12), 1408–1414 (2020). DOI: https://doi.org/10.1038/s41587-020-0591-3
- **Original RNA velocity formulation:** Gioele La Manno et al., "RNA velocity of single cells," *Nature* **560**(7719), 494–498 (2018). DOI: https://doi.org/10.1038/s41586-018-0414-6
- **Metabolic RNA labeling anchor:** Qi Qiu, Peng Hu, Xiaojie Qiu, Kiya W. Govek, Pablo G. Cámara & Hao Wu, "Massively parallel and time-resolved RNA sequencing in single cells with scNT-seq," *Nature Methods* **17**(10), 991–1001 (2020). DOI: https://doi.org/10.1038/s41592-020-0935-4
- **Public accessions:** ArrayExpress `E-MTAB-6967` / ENA `PRJEB28586` / GEO `GSE87038` / Figshare DOI `10.6084/m9.figshare.14465562` (`erythroid_lineage.h5ad`).
- **License:** Creative Commons Attribution 4.0 International (**CC BY 4.0**, https://creativecommons.org/licenses/by/4.0/). Raw `.h5ad` bytes (485.76 MB) are not redistributed in this repository; fetch them directly from upstream Figshare or `scvelo.datasets.gastrulation_erythroid()`.

## Raw File Integrity & Cohort Dimensions

- **Downloaded upstream file:** `erythroid_lineage.h5ad` (485,759,710 bytes)
- **SHA-256:** `0af49504137dc8dc930a19e3534243a121da1ddddbe28ebc5fab0470294d60d4`
- **Matrix shape:** 9,815 cells × 53,801 genes (unique cell barcodes and gene symbols)
- **Raw count layers verified:** `layers/unspliced` (4,482,102 nonzero entries, exact nonnegative integers 1 to 120) and `layers/spliced` (27,354,755 nonzero entries, exact nonnegative integers 1 to 4,855). Upstream Figshare stores sparse CSR matrices with unsorted column indices and `float32` values; lossless `.sort_indices()` and `int32` canonicalization preserves every count identically prior to full-H5AD auditing.
- **Physical embryonic harvest stages (`obs['stage']`):** E7.0 (43 cells), E7.25 (65), E7.5 (471), E7.75 (1,709), E8.0 (2,811), E8.25 (1,695), E8.5 (3,021).
- **Annotated lineage cell types (`obs['celltype']`):** Blood progenitors 1 (623), Blood progenitors 2 (2,460), Erythroid1 (2,929), Erythroid2 (1,106), Erythroid3 (2,697).
- **Barile et al. MURK genes (`var['MURK_gene'] == True`):** 89 genes in the full dataset (68 inside `scVelo`'s top 2,000 highly variable genes; 44 inside the default full-atlas top 2,000 expressed genes; 70 inside the top 5,000 expressed genes).

## Software & Audit Configuration

- **Baseline environment:** Python 3.11.0, `scvelo==0.3.4` (PyPI latest as of 2026-02-24), `scanpy==1.10.4`, `anndata==0.11.4`, `numpy==1.26.4`, `scipy==1.13.1`, `pandas==2.3.3`.
- **Lixiviant workflow:** [`expression.kinetics.velocity-audit`](https://lixiviant.ai/docs/modules/expression/kinetics-velocity-audit/) (`v2`, 5 credits, unrestricted) executed directly on the full canonical 9,815 × 53,801 `.h5ad` file across:
  - unanchored 569 targets (0 false reversals; plus blind raw-UMI finite-sample check and zero-noise single-rate moment-cone feasibility screen using blind endpoints `max(0.01, q05)` and top-5% mean);
  - chronologically anchored E7.0 → E8.5 via `obs['stage']` and an external `cohorts` TSV (byte-identical on 569 targets; plus default top 2,000 expressed, top 5,000 expressed, and 89 MURK panels);
  - live permuted-stage null control (`cohorts` randomly permuted with `seed=20261220` across 569 targets and top 2,000 expressed genes).
- **Sanitization policy:** All derived CSV and JSON tables in `data/` are sanitized human-readable summaries of public counts, baseline metrics, and documented workflow outcomes. Raw service output files and private run logs are omitted.

## Companion Artifact SHA-256 Checksums

| File | Bytes | SHA-256 |
| --- | ---: | --- |
| `data/erythroid_569gene_velocity_audit.csv` | 79,534 | `89e2ff4e94a1db42a361b0b2db347c31aea7945bd462b844fd5027854b0405e6` |
| `data/erythroid_9815cell_stage_summary.csv` | 1,256,919 | `9abeaf4b2aff9493b727f9a2230b45f69de6f08603b77a24ba2d3bc0a9275035` |
| `data/erythroid_stage_progression_summary.csv` | 917 | `5eaad257b3ea941624d70926ee3e333513c3e65bbd889f0e874ffcd1330e045f` |
| `data/velocity_alias_and_rank_controls.json` | 8,957 | `c59c1769b1d1fe868a41fc77a004e23adf185e6d795d3fe1d6abb30b6269f28f` |
| `data/wave2_anchored_2000_verified_genes.csv` | 2,420 | `718826bc3389123d4264899ae9b6591694cc8fa8a050c8dcb0c3dbefaed5fdc0` |
| `data/wave2_anchored_569_audit.csv` | 133,463 | `5369fd4e8550ea1c87aac5a69387b5226759154f84f017907bacddea80c104f1` |
| `data/wave2_anchored_summary.csv` | 1,393 | `a5362385a7213f51a61abfc76152fba03fa50ace54c6ecc72232eccbdfe43bd8` |
| `figures/erythroid-velocity-hero.png` | 271,629 | `a7e3f24008f03a39a749eac74246576af1a7a8fe1dfb765f50b9a71e73254c67` |
| `figures/erythroid-velocity-calibration.png` | 249,280 | `38f1bff00a4fc2e9170934637315ebc3815b4adf410a225366097671e27da027` |
| `figures/erythroid-velocity-calibration.svg` | 207,058 | `f6135e5c6f0aee2e0ee8a7d47245f73d22c13cf2bae315f5411c0198041b1521` |
| `figures/erythroid-velocity-calibration.json` | 2,562 | `3f4d41c10370c259d83abbd79841737e52dfb89a373f07a2ef72454493a0e109` |
| `figures/make_calibration_figure.py` | 8,126 | `410bfa61431ab503c9196fd81e21346c0ab9a8ebb4a09dece7a524260c68177a` |
| `scripts/run_scvelo_baseline.py` | 3,033 | `2d2eb19f8fc52262be24cc14121bfbddb1f264538b2e6f629fdab497ac507c54` |
| `scripts/verify_erythroid_velocity_audit.py` | 11,007 | `92245aeedea8422abe95f6ace2acbd8b25e17adcdecdce853b0a49638f21abb7` |
| `scripts/verify_erythroid_velocity_wave2.py` | 14,438 | `ba64ab29e0b04ee1d591892ab98d5fcea62483306c78412a1dfee5f6a83311df` |

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/erythroid-rna-velocity-time-reversal/
- **Lixiviant Workflows:**
  - `expression.kinetics.velocity-audit` (`v2`): https://lixiviant.ai/docs/modules/expression/kinetics-velocity-audit/
- **Upstream Baseline Tools:** `scVelo` v0.3.4 (`https://github.com/theislab/scvelo`, `https://scvelo.readthedocs.io/`), `Scanpy` v1.10.4 (`https://github.com/scverse/scanpy`), `AnnData` v0.11.4 (`https://github.com/scverse/anndata`)
- **Primary Dataset & License:** Pijuan-Sala et al. (2019), `E-MTAB-6967` / `PRJEB28586` / `GSE87038` (`https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6967`, DOI `https://doi.org/10.1038/s41586-019-0933-9`) & Barile et al. (2021), `erythroid_lineage.h5ad` (`https://doi.org/10.6084/m9.figshare.14465562`, DOI `https://doi.org/10.1186/s13059-021-02414-y`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)
