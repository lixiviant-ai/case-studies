# Agent Runbook: `which-enriched-pathways-to-show`

This directory is the self-contained public companion for the Lixiviant analysis [I have 58 enriched pathways. Which ten should I show?](https://lixiviant.ai/analyses/which-enriched-pathways-to-show/).

## Scope and Ground Truth

- **Cohort and database:** Eight paired human airway smooth muscle RNA-seq libraries across four donors (Himes et al., 2014, `GSE52778`, CC BY 4.0; gene selection matches BH at or below 0.05 across 16,139 saved DESeq2 Wald p-values) projected onto frozen Reactome Release 98 pathways (1,564 pathways of size 10 to 500 covering 7,642 eligible and 2,285 selected symbols inside a 14,001-symbol universe with 3,811 selected symbols under reference mapping `m000111`).
- **Headline counts and baselines:** On the 58-pathway exploratory intersection across 136 sensitivity settings, keeping 5 non-nested full-BH rows and swapping 5 contained rows raises 10-row coverage from 514 (52.9%) to the unique optimum of 912 of 971 shortlist hits (93.9% of shortlist hits; 912 of all 3,811 selected symbols, 23.9%), with 0 lost, 398 gained, and 59 omitted (COL1A1 drops from 7 rows to 3). Ten largest hit counts cover 826 (losing 28 ranked hits), keep-five plus BH refill covers 886 (losing 0), an exact tenth-place BH tie (~1.18e-6) swings 514 vs. 436, and covered BH gives 351.
- **59-gene swaps and 58-versus-152 counterexample:** `results/restore_59.csv` prices all 59 omitted symbols individually (cost 6 to 26 hits; 38 single-carrier): MYH10 via *EPH-Ephrin signaling* (`R-HSA-2682334`) yields 906 (losing 24 of 514), 890 (keeping all 514), or 930 in 11 rows; BCL2L11 yields 892 via FOXO vs. 886 via JNK. Expanding to all 152 full-BH pathways (BH <= 0.05; identical 514-hit baseline) yields two 956-hit maxima that both drop the exact same 22 *Muscle contraction* hits (CALD1, TPM1, TPM2); keeping all 514 lowers ten rows to 932.
- **Immutable caveats:** Neither the 58-pathway exploratory intersection nor the displayed 10 carries a separate 5% FDR guarantee. Equal-weight coverage ignores direction, fold change, ontology depth, and causality. Keep `keep_then_add` running totals separate from greedy step order. In `choose_labels.py`, `--pin` reserves a slot in both ranked and greedy arms; use `compare_panels.py` against an unpinned baseline run. All `functional.explain-pathways.v1` results in `results/` reflect archived local release-build runs (zero hosted jobs), and WebGestaltR 1.0.1 is a descriptive methods comparison only.

## Standard Verification Commands

Always run Python with `-B` so zero bytecode caches are created. Core stdlib checks run offline on frozen inputs:

```sh
python -B verify_files.py
python -B replay.py
python -B check_ten.py
python -B audit_display.py
python -B -m unittest -v
python -B verify_which_pathways.py
```

Optional SciPy cross-checks (local execution used `SciPy 1.17.0` with `NumPy 2.4.0`; `requirements-optional.txt` pins non-yanked `numpy==2.3.5`, `scipy==1.17.0`, `matplotlib==3.10.8`, verified on Python 3.12.16 with `NumPy 2.3.5`):

```sh
python -B compare_milp.py
python -B check_milp.py
python -B verify_which_pathways.py --milp
```

## Public Lixiviant Workflows

- **`functional.explain-pathways.v1`** (https://lixiviant.ai/docs/modules/functional/explain-pathways/): Minimizes cover cost over declared `active_genes` and unique-ID `terms` subject to `unexplained_gene_slack` (0 to 3,000) and `alternatives` (0 to 16). Hosted pricing is documented at 1 credit per job (https://lixiviant.ai/docs/quotes/); also callable via MCP (https://lixiviant.ai/docs/mcp/).
- **Packaged requests (`examples/`):** Six unmodified JSON request files (`cover_58_slack_59.json`, `cover_58_slack_58.json`, `cover_58.json`, `cover_58_slack_1.json`, `cover_82.json`, `cover_152.json`) verified offline by `check_panel.py`, `replay.py`, and `verify_which_pathways.py`.
- **Reading workflow outputs honestly:** Pairing `cover_58_slack_59.json` (10 optimal, 10 of 10 necessary) with `cover_58_slack_58.json` (lower bound about 10.048 equivalent rows > 10, open gap about 0.952) settles the minimum at 11 whole rows. Its 914-hit primary (adding `R-HSA-193648` *NRAGE signals death through JNK*) is the only panel among all 25 offline minima containing MAGED1 (requiring both MAGED1 and MYH10 plus >= 913 hits takes 12 rows). Returned panels on larger families need not exhaust all optima (3 of 6 on 82; 5 of 24 on 152). Isolated single-defect payloads (duplicate ID alone and duplicate gene alone) were independently refused with `invalid_row`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/which-enriched-pathways-to-show/
- **Lixiviant Workflows:**
  - `functional.explain-pathways.v1`: https://lixiviant.ai/docs/modules/functional/explain-pathways/
  - Quotes & Pricing: https://lixiviant.ai/docs/quotes/
  - MCP Integration: https://lixiviant.ai/docs/mcp/
- **Upstream Baseline Tools:** SciPy 1.17.0 (`scipy.optimize.milp`, https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html), NumPy 2.3.5 recommended pin (https://numpy.org/), WebGestaltR 1.0.1 descriptive methods comparison only (https://cran.r-project.org/web/packages/WebGestaltR/index.html, LGPL)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 98 (Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223, https://reactome.org/download-data, CC BY 4.0 https://reactome.org/license/); `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/, Artistic-2.0 https://opensource.org/license/artistic-2-0)
