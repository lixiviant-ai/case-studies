# Data Provenance & Attribution

## Primary Public Dataset

- **Study:** Yang, D., Jones, M. G., Naranjo, S., Rideout, W. M., Min, K. H. (J.), Ho, R., Wu, W., Replogle, J. M., Page, J. L., Quinn, J. J., Horns, F., Qiu, X., Chen, M. Z., Freed-Pastor, W. A., McGinnis, C. S., Patterson, D. M., Gartner, Z. J., Chow, E. D., Bivona, T. G., Chan, M. M., Yosef, N., Jacks, T., & Weissman, J. S. (2022). *Lineage tracing reveals the phylodynamics, plasticity, and paths of tumor evolution.* **Cell**, 185(11), 1905–1923.e25. https://doi.org/10.1016/j.cell.2022.04.015
- **Accessions:**
  - Zenodo: `5847462` (https://zenodo.org/records/5847462)
  - NCBI GEO: `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015)
  - NCBI BioProject: `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051)
- **License:** Creative Commons Attribution 4.0 International (`CC BY 4.0`, https://creativecommons.org/licenses/by/4.0/).
- **Organism / Privacy Scope:** *Mus musculus* (*Kras*;*Trp53* lung adenocarcinoma model); zero human-subject or clinical PII.

## Upstream Archive & Cryptographic Checksums

Raw upstream archives (`1.3 GB`) are **not** mirrored in this repository. Fetch `KPTracer-Data.tar.gz` directly from Zenodo record `5847462` and verify its SHA-256 digest before analysis:

| Upstream File | Source URL | Size (Bytes) | Verified SHA-256 |
|---|---|---:|---|
| `KPTracer-Data.tar.gz` | `https://zenodo.org/records/5847462/files/KPTracer-Data.tar.gz?download=1` | 1,304,975,216 | `cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97` |
| `KPTracer-Data/KPTracer.alleleTable.FINAL.txt` | Extracted from `KPTracer-Data.tar.gz` | 112,917,686 | `45c1f3601bc17516f395eddea734f79879236ab33f75b2e1b4e3352799b7401b` |

## Derived Public Excerpts & Synthetic Controls

- `results/telling_subclone_example.csv` and `inputs/spot_3505_Lkb1_T3_4cell_cassettes.tsv` contain 8 verbatim `(cellBC, intBC, r1, r2, r3)` rows (4 cells × 2 integration barcodes `GCCTTCAATTCCAA` and `TTTCGTCGCTCTTC`) from lung adenocarcinoma tumor `3505_Lkb1_T3` in `KPTracer.alleleTable.FINAL.txt`, reproduced under `CC BY 4.0` with full attribution to Yang et al. (2022) so `check_competing_histories.py` can verify both competing physical histories offline in under one second.
- `generate_synthetic_48cassette_benchmark.py`, `inputs/synthetic_48cassette_positive_control.tsv`, and `inputs/synthetic_48cassette_null_control.tsv` are **synthetic** assay-design fixtures (not biological KP-Tracer measurements) evaluating a 16-cell × 48-cassette recorder with 50% spanning `r1–r2` excisions under positive (12 planted clades, zero homoplasy collisions) and matched null (strictly private single-cell edits, 0 shared clades) designs.
- Figure manifests (`figures/*.json`) record exact SHA-256 hashes of every input CSV and every rendered PNG/SVG alongside `"audit": []`.

## Software Versions & Crossref-Verified Citations

- **Cassiopeia `3.0.0`** (released 2026-12-15; `cas.solver.greedy` and `cas.solver.nj` on Python 3.13.5 / TreeData 0.4.0; PyPI: https://pypi.org/project/cassiopeia-lineage/, GitHub: https://github.com/YosefLab/Cassiopeia, Docs: https://cassiopeia-lineage.readthedocs.io/): Jones, M. G., Khodaverdian, A., Quinn, J. J., Chan, M. M., Hussmann, J. A., Wang, R., Xu, C., Weissman, J. S., & Yosef, N. (2020). *Inference of single-cell phylogenies from lineage tracing data using Cassiopeia.* **Genome Biology**, 21(1), 92. https://doi.org/10.1186/s13059-020-02000-8
- **Startle `v1.1.0+`** (commit `e247f346`, CLI version `1.0`; weighted empirical-prior defaults + `--unweighted` parity on `small` and `large`, same-seed NJ and seed-42 vs. seed-7 controls; GitHub: https://github.com/raphael-group/startle): Sashittal, P., Schmidt, H., Chan, M., & Raphael, B. J. (2023). *Startle: A star homoplasy approach for CRISPR-Cas9 lineage tracing.* **Cell Systems**, 14(12), 1113–1121.e9. https://doi.org/10.1016/j.cels.2023.11.005
- **LAML `1.0.5`** (contextual reference for missing-data and heritable-silencing maximum-likelihood inference; PyPI: https://pypi.org/project/laml/, GitHub: https://github.com/raphael-group/LAML): Chu, G., Mai, U., Schmidt, H., & Raphael, B. J. (2025). *Maximum likelihood inference of time-scaled cell lineage trees with mixed-type missing data using LAML.* **Genome Biology**, 26(1), 189. https://doi.org/10.1186/s13059-025-03649-9
- **Chan et al. (2019)** (foundational CRISPR-Cas9 molecular recording lineage system): Chan, M. M., Smith, Z. D., Grosswendt, S., Kretzmer, H., Norman, T. M., Adamson, B., Jost, M., Quinn, J. J., Yang, D., Jones, M. G., Khodaverdian, A., Yosef, N., Meissner, A., & Weissman, J. S. (2019). *Molecular recording of mammalian embryogenesis.* **Nature**, 570(7759), 77–82. https://doi.org/10.1038/s41586-019-1184-5
- **Lixiviant Public Workflows:**
  - `phylo.lineage.cassette` (https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/): physical multi-site Cas9 cassette-excision and top-down dropout clade audit (`3–384` cells, `1–48` physical cassettes, `cell * cassette <= 18,432`, raw TSV up to 4 MiB, 5% error threshold).
  - `phylo.lineage.scar` (https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/): flattened independent-site empirical-prior (`alpha = 1/20`, `min_clade_size = 2`) and statistical parity (`delta = 1/20`) scar clade-interval audit (`3–1,024` cells).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- **Lixiviant Workflows:**
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `Cassiopeia` v3.0.0 (`https://pypi.org/project/cassiopeia-lineage/`, `https://github.com/YosefLab/Cassiopeia`), `Startle` v1.1.0+ (`https://github.com/raphael-group/startle`), `LAML` v1.0.5 (`https://pypi.org/project/laml/`, `https://github.com/raphael-group/LAML`)
- **Primary Dataset & License:** Yang et al. (2022), `GSE191015` / `PRJNA790051` / Zenodo `5847462` (`https://zenodo.org/records/5847462`, GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015`, DOI `https://doi.org/10.1016/j.cell.2022.04.015`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)
