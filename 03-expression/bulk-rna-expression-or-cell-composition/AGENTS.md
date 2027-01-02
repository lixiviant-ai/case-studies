# Agent Instructions: `bulk-rna-expression-or-cell-composition`

- **Canonical analysis:** https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/
- **Primary Lixiviant workflow:** https://lixiviant.ai/docs/modules/expression/audit-bulk/ (`expression.audit.bulk` v1, 10 credits hosted)
- **Platform references:** https://lixiviant.ai/docs/quotes/ and https://lixiviant.ai/docs/mcp/
- **Related analyses:** https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/ · https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/ · https://lixiviant.ai/analyses/airway-paired-donors/

## Execution rules for automated agents

1. **Always invoke Python with `-B`** (`python -B ...`) so no `__pycache__/` directories or `.pyc` files are created inside the workspace.
2. **Never submit `count_example/latent_truth_DO_NOT_SUBMIT.tsv`** to any hosted API or MCP tool; it is strictly local verification metadata documenting the three identical-distribution latent histories.
3. **Never convert TPM tables into fake integer counts** for DESeq2 or `expression.audit.bulk`. Keep linear TPM mixture sensitivity (`boundary.py`, `paired_change.py`) strictly separate from replicated integer count auditing (`count_example/`, `replay_counts.R`, `expression.audit.bulk`).
4. **Preserve scope boundaries when summarizing results:**
   - All four `GSE107011` donor pairs, the 72-scenario software grid (17 of 24 decreases rising in bulk), and the synthetic 256-gene 6v6 count matrix are software-constructed perturbations, not observed clinical cohorts.
   - `925L-10-10-75` was selected post-hoc as the single sign reversal among 12 imposed decreases with NK present; all 4 of 4 out-of-fold multi-gene point fits inferred a decrease on that contrast while distorting estimated proportions (2-type sum-to-one LS moved CD8 share from 9.47% to 13.91% despite a fixed 10% true share).
   - Exploratory checks in `new_checks/*.csv` (paired-change bounds, bulk-reading ranges, minimum marker exclusions, compatible training-mean control, PBMC row scaling, and synthetic least-squares marker exclusion) must stay labeled as exploratory analyses distinct from the primary `results/*.csv` tables.
   - DESeq2 1.54.1 calling 7 of 256 genes (`SYN_MARK` adjusted p = 6.12 × 10⁻⁴⁵) detects a genuine whole-sample bulk shift, not a false positive. Never describe 7 versus 0 as a win rate.
   - `expression.audit.bulk` audits supported bulk count matrices against a declared signature; it does not compute the two-component 22.47% within-CD8 inversion threshold and cannot infer absolute transcript copies per physical cell without external cell counts and recovery controls.
5. **Verify locally before trusting modified tables:** run `python -B verify.py`, `python -B verify_bulk_expression_composition.py`, and `python -B test_controls.py` after any edit. To re-render figures, set `LIXIVIANT_FONT_DIR` to static Inter and Source Serif 4 fonts and run `python -B figures/render_figures.py`.
6. **Respect per-source licensing:** do not redistribute raw `GSE107011` or `TIL10` matrices; link users to `sources.csv` and the [NCBI GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).
