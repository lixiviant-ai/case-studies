# Data Provenance — CRISPR Metastasis Route Aliases

## Primary Biological Dataset

- **Source:** NCBI Gene Expression Omnibus accession **GSE161363** and companion code/tree archive on **Zenodo 4243162**.
- **Citation:** Quinn, J. J., Jones, M. G., Okimoto, R. A., Nanjo, S., Chan, M. M., Yosef, N., Bivona, T. G., & Weissman, J. S. (2021). Single-cell lineages reveal the rates, routes, and drivers of metastasis in cancer xenografts. *Science*, 371(6532), eabc1944. https://doi.org/10.1126/science.abc1944
- **Files Retrieved:**
  - `GSM4905334_trees_5k.tar.gz`, `GSM4905334_character_matrices_5k.tar.gz`, `GSM4905335_meta.5k.tsv.gz` (mouse `5k` xenograft cohort: 40,969 cells across primary left lung `LL`, mediastinal lymph tissue `M` = `M1`/`M2`, right lung `RL` = right-lung-east `RE` / right-lung-west `RW`, and liver `Liv`, following Quinn et al.'s `Sample2` anatomical grouping).
  - `GSM4905340_trees_100k.tar.gz`, `GSM4905341_meta.100k.tsv.gz` (mouse `100k` xenograft cohort: 5,987 cells across primary left lung `LL`, mediastinal tissue `MS`, and dissected lung/chest quadrants `SE`, `NW`, `SW`, `NE`).
  - `MetastasisTracing-master.zip` (Zenodo 4243162; reference Sankoff/FitchCount parsimony scripts).
- **Clone Selection & Monochrome-Subtree Contraction:** For each published Cassiopeia processed tree (`hybrid_priors` preferred), unary pass-through nodes were removed and every maximal subtree whose descendant leaves all share a single anatomical organ was contracted into one representative leaf clade of that organ. Monochrome-subtree contraction is strictly parsimony-exact (independently verified against uncontracted trees on every clone). All 23 multi-organ clones within `phylo.migration.raw`'s hierarchy mode scope (at most 16 leaf clades, branching degree at most 4, 3–5 anatomical sites with primary site `LL`) were audited without cherry-picking.

## Lixiviant Workflows Executed

- `phylo.migration.raw` (hierarchy mode, exact minimum-parsimony migration model, α = 0.05, primary site `LL`, evaluated at `budget_delta = 0` for exact `L*` and `budget_delta = 1` for `L* + 1`).
- `phylo.lineage.strict.raw` (strict single-gain, no-loss scarring check, α = 0.05) on full uncontracted `m5k` Cas9 character matrices.
- `phylo.scar.statistical.raw` (statistical Cas9 recorder audit, α = 0.05, evaluated across all three recorder models accounting for site dropout, irreversible scarring, and empirical collision rates) on full uncontracted `m5k` Cas9 character matrices.
