# Upstream Public Inputs (`GSE161363` & Zenodo `4243162`)

This companion repository distributes **zero raw GEO archives or raw tree/matrix tarballs**. All primary files are open-access and retrieved directly from NCBI GEO and Zenodo using the URLs and SHA-256 checksums recorded in `gse161363_upstream_accessions.json`.

## Primary Dataset & License

- **Publication:** Quinn, J. J. et al. (2021). Single-cell lineages reveal the rates, routes, and drivers of metastasis in cancer xenografts. *Science*, 371(6532), eabc1944. https://doi.org/10.1126/science.abc1944
- **NCBI GEO Series:** [`GSE161363`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363) (`GSM4905334`–`GSM4905342`, Open Access)
- **Zenodo Companion Archive:** Record [`4243162`](https://zenodo.org/records/4243162) (`https://doi.org/10.5281/zenodo.4243162`, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))

## Cohort Structure

1. **`5k` (`GSM4905334` trees & Cas9 character matrices, `GSM4905335` metadata; 40,969 cells):** Four anatomical groupings following Quinn et al.'s `Sample2` annotation — primary left lung (`LL`), mediastinal lymph tissue (`M` = `M1`/`M2`), right lung (`RL` = `RE`/`RW`), and liver (`Liv`). Six-site `sampleID` sensitivity splits `M` into `M1`/`M2` and `RL` into `RE`/`RW`.
2. **`100k` (`GSM4905340` trees & character matrices, `GSM4905341` metadata; 5,987 cells):** Six dissected sites (`sampleID`) — `LL`, `MS`, `SE`, `NW`, `SW`, `NE`.
3. **`10k` (`GSM4905338`–`GSM4905339`) & `30k` (`GSM4905336`–`GSM4905337`):** Audited separately; `10k` yields 8 multi-organ clones within `phylo.migration`'s 128-clade limit (`results/gse161363_migration_10k.csv`) and `30k` yields 0 within bound.

## Lossless Monochrome-Subtree Contraction

For each published Cassiopeia processed tree, unary pass-through nodes are removed and maximal subtrees whose descendant leaves all share a single anatomical organ are contracted losslessly to one representative leaf clade. Both `phylo.migration` (server-side on raw Newick inputs up to 5,000 raw cells and 128 contracted monochrome clades) and the standalone verifier (`../verify_metastasis_aliases.py`) preserve exact minimum migration cost and every optimal directed transition set.
