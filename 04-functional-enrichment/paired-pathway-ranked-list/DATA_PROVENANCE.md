# Data Provenance, Row Counts, and Verification Scope (`paired-pathway-ranked-list`)

All matrices, rankings, gene sets, mapping fixtures, and rendered dark-plate graphics in this study are 100% original synthetic constructions created to isolate an exact information-loss boundary after RNK export. No human, clinical, patient, or external GEO records are used or redistributed.

## Frozen File Row Counts and Input Digests

Every data-row count below was computed programmatically via Python `csv.reader` (excluding the single header row for `.csv` and `.tsv` files; counting all lines for headerless `.rnk` and `.gmt` files):

| File | Programmatic Row Count | Structure & Notes |
| :--- | ---: | :--- |
| `data/original_overlap.tsv` | 100 data rows | Header `gene, S1..S8`; 16 scaled copies of A/B (`A10..A17`, `B10..B17`) + 84 constant background rows |
| `data/original_apart.tsv` | 100 data rows | Header `gene, S1..S8`; B-group donor columns reversed relative to `original_overlap.tsv` |
| `data/original.rnk` | 100 headerless rows | Tab-separated gene and signed row sum; SHA-256 `cd03fbc0f17524597ef9155d938fc2ea133317dde2c351bdbc98ddc2e5a6bd01` (byte-identical from both matrices) |
| `data/original.gmt` | 2 gene sets | `TARGET` (16 members) and `REFERENCE` (20 members), disjoint |
| `data/distinct_overlap.tsv` | 100 data rows | Header `gene, S1..S8`; 16 distinct non-proportional targets (`G00..G15`) + 84 integer background rows (`G16..G99`) |
| `data/distinct_apart.tsv` | 100 data rows | Header `gene, S1..S8`; rows `G08..G15` donor-reversed (`build_distinct.py`, NumPy PCG64 seed 731) |
| `data/distinct.rnk` | 100 headerless rows | Tab-separated gene and 9-decimal half-even rounded paired t-statistic; SHA-256 `ce737ad6213e8ca4f909c05c3620bf13fd1313fe1a68b5459098959421f9f3d0` |
| `data/distinct.gmt` | 2 gene sets | `TARGET` (16 members) and `REFERENCE` (20 members), disjoint |
| `results/placements.csv` | 56 data rows | All 56 placements of B's three decreases (20 at 0 shared, 30 at 1 shared, 6 at 2 shared) |
| `results/gseapy.csv` | 8 data rows | 2 panels x 2 studies x 2 gene sets (`TARGET`, `REFERENCE`) from pinned GSEApy 1.3.2 `prerank` |
| `results/es_by_sign.csv` | 256 data rows | All 256 sign patterns `S1..S8`, exact ES fractions, and inclusive `|ES| >= 13/14` tail flags |
| `results/engine_by_sign.csv` | 512 data rows | 2 studies x 256 sign patterns comparing `prerank_rs` absolute ES against exact integer walk |

## Verification Scripts and Distinct Scopes

Three offline Python verification scripts cover complementary, strictly separated checks (zero network calls or API keys):

1. **`verify_files.py` and `exact.py` (Python 3.10+ standard library):** Verify all 35 companion SHA-256 digests (`SHA256SUMS.txt`), all 56 raw and row-L1 normalized placements, both shared RNK digests, exact walks 25/42 and 13/14, and all 256 nine-decimal (plus 6- and 12-decimal) sign-flip tails.
2. **`check_packages.py` (Python 3.11+ with pinned `requirements.txt`):** Regenerates both distinct matrices (`build_distinct.py`), confirms 114 exact SciPy `permutation_test` sum tests and 51,200 paired t-statistics, runs four pinned GSEApy 1.3.2 `prerank` file checks (`results/gseapy.csv`), and compares all 512 `prerank_rs` raw ES magnitudes within 10^-12 (`results/engine_by_sign.csv`). It does not test the supplemental leading-edge, S1 reversal, or correlation claims.
3. **`check_leading_edge.py` (Python 3.10+ stdlib; `--packages` requires Python 3.11+ with `requirements.txt`):** Independently reads the eight `data/*` files with zero reliance on `exact.py` or stored result CSVs. It verifies Pearson correlations (+0.745356, +0.149071, −0.447214), sign variances (89, 71, 53), all 100 observed walk points, ordered leading-edge genes (16/16 vs. 8/16 on S8), S1 control peaks (3/4 at rank 37 vs. 20/21 at rank 20), and all 512 nine-decimal signed walks. With `--packages`, it also checks both pinned and upstream default GSEApy 1.3.2 settings and verifies all six positive peaks, rank positions, `Tag %` counts, and ordered `Lead_genes` lists.

## Software Versions and Upstream Default Parity Check

Pinned `requirements.txt` versions (`numpy==2.3.5`, `pandas==2.2.3`, `scipy==1.17.0`, `gseapy==1.3.2`) were independently replayed on CPython 3.13.5 and CPython 3.12.16. Live PyPI lookup confirmed `gseapy==1.3.2` is the latest release.

| GSEApy 1.3.2 `prerank` configuration | Panel 1 TARGET ES / NES / printed nominal p-value | Panel 2 TARGET ES / NES / printed nominal p-value |
| :--- | :--- | :--- |
| Pinned companion (10,000 permutations, seed 731, 1 thread, weight 1) | 0.595238 / 1.883126 / 0.00484496 | 0.928571 / 2.390620 / 0.0 |
| Upstream defaults (1,000 permutations, seed 123, 4 threads, weight 1) | 0.595238 / 1.868028 / 0.0 | 0.928571 / 2.404541 / 0.0 |

Printed nominal p-values of 0.0 arise from finite gene-set permutation draws and never represent mathematical probability zero.

## Verified Local Rust Workflow and Independent Verifier Scope

The canonical article's gene-ID ambiguity section reports outcomes from a **local Rust workflow and independent verifier** for `functional.paired-pathways.v1` across eight valid synthetic 8-donor test fixtures (2- to 4-row matrices enforcing two mutually exclusive one-to-one assignments, not mixtures) plus one separate malformed row-length control refused before inference. Zero hosted API jobs were submitted and zero credits were spent. Valid cases used row L1 scaling, common 256 paired sign assignments, a 5% false discovery rate target, and required survival across all admitted mappings. Public hosted limits for `functional.paired-pathways.v1` are 5 credits per run, 4 to 32 donor pairs (4 to 16 full sign set; 17 to 32 conditional subgroup), up to 65,000 rows, 10,000 pathways, 2,000,000 memberships, and 64 MiB JSON or gzip requests.

## Rights and Licensing for Synthetic Tables and Rendered Graphics

Both the scripts and usage documentation and all **original synthetic data tables (`data/*`, `results/*.csv`) and rendered dark-plate graphics (`figures/*.png`, `figures/*.svg`, `figures/*.json`)** in this companion directory are original Lixiviant works released under the [MIT License](https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE), aligning with the repository root README and license terms. Complete file digests are locked in `SHA256SUMS.txt` and `sha256_manifest.json`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-pathway-ranked-list/
- **Lixiviant Workflows:**
  - `functional.paired-pathways.v1` (5 credits): https://lixiviant.ai/docs/modules/functional/paired-pathways/
  - `functional.preranked.launch_v2` (5 credits, rank-only reference): https://lixiviant.ai/docs/modules/functional/preranked/
  - `functional.rotation-pathways.v1` (5 credits, covariate-adjusted rotation reference): https://lixiviant.ai/docs/modules/functional/rotation-pathways/
- **Platform Guides & Policies:** Inputs (https://lixiviant.ai/docs/inputs/), Quotes (https://lixiviant.ai/docs/quotes/), Results (https://lixiviant.ai/docs/results/), MCP (https://lixiviant.ai/docs/mcp/), Privacy (https://lixiviant.ai/privacy/), Terms (https://lixiviant.ai/terms/)
- **Upstream Baseline Tools & Methods:**
  - GSEApy 1.3.2: https://gseapy.readthedocs.io/en/latest/run.html#gseapy.prerank (DOI https://doi.org/10.1093/bioinformatics/btac757)
  - Broad GSEA FAQ #7 & User Guide: https://docs.gsea-msigdb.org/GSEA/GSEA_FAQ/#7-can-i-use-gsea-to-analyze-paired-samples (DOI https://doi.org/10.1073/pnas.0506580102) and https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/
  - SciPy 1.17.0 (`permutation_test`): https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html (DOI https://doi.org/10.1038/s41592-019-0686-2)
  - NumPy 2.3.5 (https://numpy.org/) and pandas 2.2.3 (https://pandas.pydata.org/)
  - Winkler et al. 2014 (sign-flipping): https://doi.org/10.1016/j.neuroimage.2014.01.060
  - Wu et al. 2010 (ROAST): https://doi.org/10.1093/bioinformatics/btq401
- **Primary Dataset & License:** 100% synthetic constructed 8-donor tables and rendered graphics (zero human or clinical records), licensed under the MIT License (https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE)
