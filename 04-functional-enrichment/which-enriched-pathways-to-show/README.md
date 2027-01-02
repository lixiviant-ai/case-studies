# I have 58 enriched pathways. Which ten should I show?

![Two-panel dark chart of 58 Reactome 98 pathways (971 shortlist hits) in GSE52778 airway smooth muscle. Left: 5 kept BH rows cover 514 hits, and 5 added rows raise the total to 642, 758, 816, 872, and 912, leaving 59 omitted. Right: 5 dropped BH rows (28-46 hits) are nested in kept rows (COL1A1 drops from 7 to 3 rows); 514 stay, 0 lost, 398 gained.](figures/pathway-selection-five-swaps-hero.png)

*Five swaps raise ten-row shortlist coverage from 514 to 912 of 971 distinct hits (93.9% of shortlist hits; 912 of all 3,811 selected symbols, 23.9%) without losing any of the 514 original hits. Left: cumulative coverage in keep-then-add order across the five retained BH rows (teal) and five added replacements (hatched coral) against the 971-hit ceiling (59 omitted). Right: the five dropped BH rows (four nested inside Extracellular matrix organization and Smooth Muscle Contraction nested inside Muscle contraction; COL1A1 drops from 7 to 3 rows) and the 971-hit transition (514 kept, 0 lost, 398 gained, 59 omitted). Data: Himes et al. (2014) GSE52778 and Reactome Release 98 (CC BY 4.0).*

Reproducible companion repository for the Lixiviant analysis [I have 58 enriched pathways. Which ten should I show?](https://lixiviant.ai/analyses/which-enriched-pathways-to-show/).

## Headline Finding

The original study used four donors with one dexamethasone-treated and one untreated library each (Himes et al., 2014, GEO accession `GSE52778`). We used 58 human Reactome Release 98 pathways that passed the Benjamini-Hochberg (BH) threshold of 0.05 in every one of 136 exploratory settings. For the display, we counted selected symbols under the reference mapping `m000111`.

Five of the ten pathways with the smallest full-background adjusted p-values already contain all 514 distinct hits represented by the ranked ten. Keeping those five and changing the other five reaches the unique ten-row maximum of 912 of 971 shortlist hits (93.9%), or 912 of 3,811 selected symbols overall (23.9%). All 514 stay, 398 enter and 59 shortlist hits remain outside the display.

Key scope limits and extensions in this repository:

- **Baselines and recovery of omitted genes.** The ten largest hit counts give 826 hits and lose 28 ranked hits. Keeping five rows and refilling by BH when a row adds a hit gives 886 and keeps all 514. [The lookup for all 59 omissions](results/restore_59.csv) solves two ten-row problems per symbol. Relative to 912, requiring one omitted gene costs 6 to 26 hits (`cost_vs_912`). Requiring that gene and all 514 ranked hits costs 22 to 38 (`protected_cost_vs_912`). Restoring MYH10 via *EPH-Ephrin signaling* (`R-HSA-2682334`) reaches 906 in the first case and 890 in the second. Adding it as row eleven reaches 930.
- **Controlled 58-versus-152 counterexample:** Allowing all 152 pathways passing full-background BH at or below 0.05 leaves the 514-hit ranked baseline unchanged, yet both panels reaching 956 of 1,264 hits drop the exact same 22 original ranked hits (all in *Muscle contraction*, including CALD1, TPM1, and TPM2; retaining all 514 lowers ten-row coverage to 932).
- **Statistical and biological scope.** The [upstream check](https://github.com/lixiviant-ai/case-studies/blob/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/DATA_PROVENANCE.md) applied gene-level BH at 0.05 across 16,139 saved DESeq2 Wald p-values. Of 4,068 genes passing, 3,811 were among the 13,919 mapped Ensembl IDs. The archived selection maps to 3,811 distinct symbols under `m000111`. The 58-pathway intersection and the displayed ten have no separate 5% FDR guarantee. Equal-weight coverage ignores effect size, sign, ontology depth and causality. Titles such as *Neuronal System* and *Leishmania infection* reflect gene membership alone.

## Core Offline Reproduction (Python 3.10+ Standard Library Only)

The core Python checks run offline on frozen inputs using the Python 3.10+ standard library. They verify every SHA-256 checksum, rebuild all 27 offline CSV tables (19 via `replay.py` and 9 via `audit_display.py`, sharing byte-identical `shortlist.csv`), verify the 339-mark integer bound and family bounds (`bounds.json`), run all 12 unit tests, and execute `verify_which_pathways.py`:

```sh
python -B verify_files.py
python -B replay.py
python -B check_ten.py
python -B audit_display.py
python -B -m unittest -v
python -B verify_which_pathways.py
```

Run `choose_labels.py` on `results/shortlist.csv` or supply a separate UTF-8 pathway CSV with `id,name,full_bh,active_hits`. Every row is eligible. Use distinct space-separated selected symbols in `active_hits`. A pin reserves a slot in both panels. The ranked method fills the remaining slots by BH, while greedy adds as many uncovered hits as possible at each step. Run `compare_panels.py` on two output `genes.csv` files from the same gene universe to compare a pinned run with the original. Use a fresh output directory for each selection and a new output file for each comparison.

```sh
python -B choose_labels.py results/shortlist.csv --slots 10 --out original
python -B choose_labels.py results/shortlist.csv --slots 10 --pin R-HSA-2682334 --out myh10
python -B choose_labels.py results/shortlist.csv --slots 10 --pin R-HSA-2682334 --pin R-HSA-397014 --out myh10_keep514
python -B compare_panels.py original/genes.csv myh10/genes.csv --base greedy --out changes_912_to_906.csv
python -B compare_panels.py original/genes.csv myh10/genes.csv --out changes_514_to_906.csv
python -B compare_panels.py original/genes.csv myh10_keep514/genes.csv --out changes_514_to_890.csv
```

## Optional SciPy Comparison and Figure Regeneration

Local SciPy cross-checks (`compare_milp.py` covering 14 core checks + 25 eleven-row minima; `check_milp.py` covering 130 family, single-gene, and two-gene objectives; `find_weights.py` regenerating alternate integer weights) were executed on `SciPy 1.17.0` with `NumPy 2.4.0` (later yanked on PyPI for a backward-compatibility bug). Recommended pins in `requirements-optional.txt` specify non-yanked `numpy==2.3.5`, `scipy==1.17.0`, and `matplotlib==3.10.8`, independently verified on Python 3.12.16 with `NumPy 2.3.5` and `SciPy 1.17.0`:

```sh
python -m pip install -r requirements-optional.txt
python -B compare_milp.py
python -B check_milp.py
python -B verify_which_pathways.py --milp
python -B find_weights.py alt_bounds.json
python -B audit_display.py --weights alt_bounds.json --out rebuilt_alt
```

To regenerate both `1600x900` dark-plate figures, install `matplotlib==3.10.8` and `numpy==2.3.5`, set `LIXIVIANT_FONT_DIR` to a folder holding static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run:

```sh
python -B figures/render_figures.py
```

## Archived Local `functional.explain-pathways.v1` Results and Hosted Contract

The local workflow tables (`results/explain_pathways_local_summary.csv` and `results/explain_pathways_decoded_panels.csv`) are archived observations from a local release build of [`functional.explain-pathways.v1`](https://lixiviant.ai/docs/modules/functional/explain-pathways/) (zero hosted jobs submitted). Public checks (`check_panel.py`) score supplied pathway IDs against the frozen inputs; repeating the original workflow execution and its malformed-input checks requires access to the corresponding build.

The [workflow page](https://lixiviant.ai/docs/modules/functional/explain-pathways/) lists 1 credit per hosted run, up to 25,000 active genes, 10,000 terms with unique IDs, 2,000,000 memberships, `unexplained_gene_slack` from 0 to 3,000 and `alternatives` from 0 to 16. The default cost of 1 per pathway defines the optimization objective in these requests. The [quote guide](https://lixiviant.ai/docs/quotes/) describes how to check a hosted price. All six requests in `examples/` were run locally, including the two requests for the 912- and 913-hit targets.

| Request file (`examples/`) | Active genes / terms | Slack (target hits) | Local outcome | Returned size | Bounds in equivalent rows (lower / upper, gap) | Verified hits (omitted) | Confirmed necessary / alternatives / unresolved |
| :--- | :---: | :---: | :--- | ---: | :---: | :---: | :---: |
| `cover_58_slack_59.json` | 971 / 58 | 59 (>= 912) | Optimal (exact match) | 10 | 10 / 10 (gap 0) | 912 (59) | 10 / 0 / 0 |
| `cover_58_slack_58.json` | 971 / 58 | 58 (>= 913) | Feasible with open gap | 11 | ~10.048 / 11 (gap ~0.952) | 914 (57) | 0 / 9 / 11 |
| `cover_58.json` | 971 / 58 | 0 (971) | Optimal (exact match) | 19 | 19 / 19 (gap 0) | 971 (0) | 18 / 1 / 0 |
| `cover_58_slack_1.json` | 971 / 58 | 1 (>= 970) | Optimal (exact match) | 18 | 18 / 18 (gap 0) | 970 (1: MAGED1) | 17 / 1 / 0 |
| `cover_82.json` | 1,029 / 82 | 0 (1,029) | Optimal (exact match) | 21 | 21 / 21 (gap 0) | 1,029 (0) | 19 / 2 / 0 |
| `cover_152.json` | 1,264 / 152 | 0 (1,264) | Optimal (exact match) | 38 | 38 / 38 (gap 0) | 1,264 (0) | 34 / 4 / 0 |

Notes on those archived runs:

- **Slack 58 primary panel and alternatives:** The 11-row primary covers 914 hits by adding *NRAGE signals death through JNK* (`R-HSA-193648`, adding MAGED1 and BCL2L11) and is the only panel among all 25 offline minima containing MAGED1 (`results/eleven_at_least_913.csv`). None of the 9 returned alternatives was marked optimal by the workflow; 4 of the 10 total returned panels (primary plus 3 size-11 alternatives at 930, 915, and 919 hits) match the 25 offline minima. Requiring both MAGED1 and MYH10 plus at least 913 hits takes 12 rows (`results/both_required.csv`, offline analysis).
- **Partial optima on larger families and malformed-input controls:** `cover_82.json` returned 3 of 6 total optima and `cover_152.json` returned 5 of 24 total optima (counting the primary). The local build rejected three malformed inputs at intake. They tested a duplicate pathway ID alone, a repeated gene within a term alone and both defects together. Each produced `invalid_row` and no scientific output.
- **Descriptive methods note on WebGestaltR 1.0.1:** WebGestaltR 1.0.1 (CRAN 2026-08-05, LGPL) was not installed locally. Its manual and `weightedSetCover` source accept caller-supplied pathway costs (inverse log significance is an example; unit costs with `topN` set to 10 match the unweighted objective, while significance weights answer a different trade-off).
- **Hosted quote payload example:** After inspecting https://lixiviant.ai/docs/inputs/, https://lixiviant.ai/docs/quotes/, https://lixiviant.ai/docs/jobs/, https://lixiviant.ai/docs/results/, and https://lixiviant.ai/terms/, upload one JSON file from `examples/` and request an upfront quote:

```json
{
  "workflow": "functional.explain-pathways.v1",
  "inputs": {"request": "<request upload id>"},
  "options": {}
}
```

## Repository Contents

| Path | Role |
| :--- | :--- |
| `choose_labels.py`, `compare_panels.py` | Standalone Python 3.10+ stdlib utilities for ranked-versus-greedy figure audits, `--pin` testing, and gene-level panel diffs. |
| `audit_display.py`, `bounds.json` | Offline stdlib verifier rebuilding the 9 display-audit CSVs (extended baselines, 59-gene recovery, carrier swaps, 58/82/152 maxima, 25 eleven-row minima, and two-gene checks). |
| `replay.py`, `check_ten.py`, `check_panel.py`, `verify_which_pathways.py`, `verify_files.py` | Offline core table rebuilder (19 CSVs), 339-mark bound verifier, decoded-panel validator, zero-Lixiviant verifier, and SHA-256 manifest check. |
| `compare_milp.py`, `check_milp.py`, `find_weights.py` | Optional `scipy.optimize.milp` / `linprog` cross-checks (14 core + 25 slack-58 + 130 display-audit checks + weight discovery). |
| `test_choose_labels.py`, `test_study.py` | 12 deterministic `unittest` tests covering the 5-vs-6 greedy control, cutoff ties, row-order invariance, negative controls, pins, and 6 workflow payloads. |
| `input/` | 9 frozen upstream files from commit `61497b3f1d1135611f0cc9576b4fdbd479671489` plus `ten_marks.json` (339-mark weights). |
| `results/` | 29 CSV tables: 19 core rebuilt tables, 8 display-audit revision tables (sharing byte-identical `shortlist.csv`), and 2 archived local workflow summary tables. |
| `examples/` | 6 unmodified JSON request files for `functional.explain-pathways.v1`. |
| `figures/` | `lixfig.py`, `render_figures.py`, both `1600x900` dark-plate PNGs, outlined SVGs, `.json` manifests (`audit == []`), `Captions.md`, and `README.md`. |
| `DATA_PROVENANCE.md`, `sources.csv`, `SHA256SUMS.txt`, `sha256_manifest.json` | Complete upstream attribution, licensing, programmatic CSV row counts, and SHA-256 digests. |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/which-enriched-pathways-to-show/
- **Lixiviant Workflows:**
  - `functional.explain-pathways.v1`: https://lixiviant.ai/docs/modules/functional/explain-pathways/
  - Quotes: https://lixiviant.ai/docs/quotes/
  - MCP Integration: https://lixiviant.ai/docs/mcp/
- **Related Analyses:**
  - Background choice: https://lixiviant.ai/analyses/enrichment-background-same-hits/
  - Identifier mapping flips: https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
  - Paired-pathway ranked list: https://lixiviant.ai/analyses/paired-pathway-ranked-list/
  - fgsea, GSEApy, and topGO BH FDR audit: https://lixiviant.ai/analyses/fgsea-gseapy-topgo-bh-fdr-audit/
- **Upstream Baseline Tools:** SciPy 1.17.0 (`scipy.optimize.milp`, https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html), NumPy 2.3.5 recommended pin (https://numpy.org/), WebGestaltR 1.0.1 descriptive methods comparison only (CRAN https://cran.r-project.org/web/packages/WebGestaltR/index.html, LGPL)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 98 (Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223, https://reactome.org/download-data, CC BY 4.0 https://reactome.org/license/); `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/, Artistic-2.0 https://opensource.org/license/artistic-2-0)
