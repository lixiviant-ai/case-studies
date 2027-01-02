---
name: which-enriched-pathways-to-show
description: Audit a pathway enrichment shortlist for ten-row figure display, compare adjusted-p ranking against coverage selection with explicit pins and gene-level diffs, verify upper bounds offline, and prepare inverse cover requests for Lixiviant functional.explain-pathways.v1.
---

# Pathway Figure Selection & Coverage Audit Skill

Use this skill when a researcher has dozens of enriched pathways (such as 58 Reactome terms) and a fixed row budget (such as 10 rows in a bar or dot plot) and needs to decide which pathways to display, inspect omitted and lost genes, price single-gene swaps, protect required biological labels or genes, and report denominators transparently.

## Workflow Steps

1. **Freeze upstream eligibility and denominators first.**
   Lock one contrast, species, pathway database release, identifier namespace, background universe, and statistical threshold. Never recalculate Benjamini-Hochberg (BH) adjusted p-values on only the displayed rows. Separate shortlist hit denominators (here 971 hits across 58 pathways) from all selected genes (here 3,811 in a 14,001-symbol universe).
2. **Prepare the four-column eligible CSV.**
   Export UTF-8 CSV with distinct headers `id,name,full_bh,active_hits`, where `active_hits` contains space-separated distinct selected symbols belonging to each pathway (convert slash-separated strings like `A/B/C` to `A B C`).
3. **Run the offline comparison with `choose_labels.py` and `compare_panels.py`.**
   ```sh
   python -B choose_labels.py results/shortlist.csv --slots 10 --out original
   python -B choose_labels.py results/shortlist.csv --slots 10 --pin R-HSA-2682334 --out myh10
   python -B compare_panels.py original/genes.csv myh10/genes.csv --base greedy --out changes_912_to_906.csv
   python -B compare_panels.py original/genes.csv myh10/genes.csv --out changes_514_to_906.csv
   ```
   Remember that `--pin` reserves a slot in **both** the ranked arm and the greedy arm (`--pin R-HSA-2682334` lowers the pinned run's own ranked arm from 514 to 459). Always use `compare_panels.py` against an unpinned baseline run when reporting changes relative to the original ranked or coverage panel.
4. **Compare all eligible carriers before pinning a pathway for a gene.**
   Single-carrier genes (38 of 59 omitted symbols here, such as MYH10 in `R-HSA-2682334` or MAGED1 in `R-HSA-193648`) map one-to-one to a pathway pin. Multi-carrier genes (such as BCL2L11: 892 hits via `R-HSA-9614657` vs. 886 via `R-HSA-193648`) require checking every eligible carrier or adding an explicit gene constraint, and multi-gene requests must be solved jointly.
5. **Verify optimality bounds and eligibility sensitivity before generalizing.**
   Greedy selection has no general optimality guarantee (demonstrated by the 3-row 5-vs-6 failure test in `test_choose_labels.py`), and broader eligibility pools can drop ranked hits (on all 152 full-BH pathways here, both 956-hit maxima drop 22 *Muscle contraction* hits). Verify exact optimality offline using `check_ten.py`, `audit_display.py`, `verify_which_pathways.py`, or optional `compare_milp.py` and `check_milp.py`.
6. **Optional inverse minimum-cover check via Lixiviant `functional.explain-pathways.v1`.**
   When you need the minimum number of equal-cost pathways covering at least a target number of active genes (with deterministic lower bounds, confirmed necessary terms, and competing alternatives), prepare a JSON payload matching `examples/cover_58_slack_59.json` and review the workflow specification at https://lixiviant.ai/docs/modules/functional/explain-pathways/ and upfront quotes at https://lixiviant.ai/docs/quotes/ (also callable via https://lixiviant.ai/docs/mcp/). Check decoded returned IDs offline with `check_panel.py`.

## Reporting Checklist

- State the exact display goal, tie-break rule, pinned constraints, and both denominators (shortlist hits and all selected genes).
- Disclose that an exploratory shortlist or displayed subset carries no separate 5% FDR guarantee.
- Clarify that equal-weight hit coverage ignores fold change, direction, ontology depth, and causal mechanism.
- Publish the full eligible shortlist, omitted hit list, and lost-versus-gained gene diffs beside the figure.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/which-enriched-pathways-to-show/
- **Lixiviant Workflows:**
  - `functional.explain-pathways.v1`: https://lixiviant.ai/docs/modules/functional/explain-pathways/
  - Quotes & Pricing: https://lixiviant.ai/docs/quotes/
  - MCP Integration: https://lixiviant.ai/docs/mcp/
- **Upstream Baseline Tools:** SciPy 1.17.0 (`scipy.optimize.milp`, https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html), NumPy 2.3.5 recommended pin (https://numpy.org/), WebGestaltR 1.0.1 descriptive methods comparison only (https://cran.r-project.org/web/packages/WebGestaltR/index.html, LGPL)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 98 (Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223, https://reactome.org/download-data, CC BY 4.0 https://reactome.org/license/); `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/, Artistic-2.0 https://opensource.org/license/artistic-2-0)
