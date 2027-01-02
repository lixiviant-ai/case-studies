# AGENTS.md: Automated Verification and Workflow Guide (`rna-seq-sample-sheet-deseq2`)

This file provides coding agents and research assistants with locked denominators, offline verification commands, scientific guardrails, and exact public Lixiviant workflow documentation links for the RNA-seq sample-sheet audit study.

## Locked Study Scope and Denominators

- **Primary Dataset (`pasilla`, LGPL):** The seven-library *Drosophila melanogaster* `pasilla` example from GEO GSE18508 (Brooks et al. 2011; `bioc/pasilla` v1.43.0, commit `87f44574a7dfebb18c02655bb60571bf7334edba`): 7 libraries (4 untreated, 3 treated; 3 single-read, 4 paired-end) across 14,599 genes, with 8,148 genes having at least 10 counts in at least 3 libraries (full 14,599-gene depths fixed before filtering). We fetch the pinned source files on demand and verify their hashes via `fetch_pasilla.py`.
- **Twofold Shortlist Stability (`shortlist_results/`, `Shortlist_Methods.md`):** Under ordinary mean CPM, 284 genes start at >=2x (169 treated-higher, 115 untreated-higher; all arm means nonzero). Under `L02`/`L03` (`single_2`, exchanging `untreated2` and `treated1`): 26 keep direction and >=2x, 245 keep direction <2x, 11 reverse <2x, 2 reverse >=2x (271/284 keep direction; 28 stay >=2x; recomputed list has 46 genes including 18 newcomers; 2,324 reversals across 8,148 genes). Across all 6 layout-preserving single exchanges (`U1/T1` 43, `U2/T1` 26, `U3/T2` 31, `U3/T3` 37, `U4/T2` 30, `U4/T3` 39): 244 keep direction yet dip <2x once+, 36 reverse <2x, 4 reverse >=2x (`FBgn0052700`, `FBgn0052939`, `FBgn0053868`, `FBgn0259740`), and 0/284 hold direction and >=2x in all 6 (265/284 ruled out by starting ratio alone: 157/169 below 16/3 and 108/115 below 15/2; rebuilding at 1.5x gives 31/846, at 3x gives 0/105; 3 all-six reversing genes `FBgn0030109`, `FBgn0037489`, `FBgn0261530` started at 1.011, 1.006, 1.021). Common-layout-mix sensitivity (`3/7 SR + 4/7 PE`): 293 initial, 236 same-dir all 6, 52 rev <2x, 5 rev >=2x, 0 hold both, 292 ever <2x, union 6,438, positional 6,322/8,148.
- **Severe 6-Label Positional Error (`results/sensitivity.csv`):** Flips 6/7 conditions and 2/7 layouts while keeping totals (3/4), layout margins, Cramér's V (1/6), and rank (3/3); reverses 6,912/8,148 (84.8%, 147 >=2x both ways, 0 zero-arm; retains 0/284) via $D_{\mathrm{pos}} = -\frac{3}{4}(T - U) + \frac{7}{12}(U - x)$. Exploratory `FBgn0000071` flips from 54.33 vs. 8.21 CPM (6.62x) to 7.83 vs. 43.08 (0.18x).
- **Targeted Confirmation, Three-Loss Duality & Quartet Cuts (`shortlist_results/confirmations.csv`, `results/design.csv`):** Under independently established layouts, within-layout totals (18 compatible allocations), and unanimous agreement, confirming the full sheet needs 3 agreeing records (`{treated1, treated2, treated3}` or `{treated1, untreated3, untreated4}`, matching the 2 of 35 three-library losses breaking `~ type + condition`, including balanced 4-library `confounded.tsv` rank 2/3). Protecting `FBgn0000071` ordinary mean CPM >=2x needs only 2 agreeing records (`treated1`, `treated3`; ratios 6.618, 2.037, 2.058), while common-layout mix drops to 1.956 and still needs 3; direction-only has 6 size-2 pairs. `results/design.csv` spans 9 Quartet-inspired reference-repeat layouts (27 rows; 45 to 90 repeats of `D5`, `D6`, `F7`, `M8`, NOT biological donors; adapted from Yu et al. 2023, CC BY 4.0) + 2 `pasilla` layouts (2 rows) = 11 layouts / 29 rows; `with_reference` (`Split + D6`) breaks on losing the 5 `D5` batches or the 5 `M8` batches (losing all 5 `F7` batches leaves `D5` vs. `M8` intact).
- **Baselines & Local `expression.intake` Controls (`results/expression_intake_summary.csv`):** R 4.6.2 / DESeq2 1.54.1 / SummarizedExperiment 1.44.0 rejected `out_of_order` at object construction and constructed `keyed` and `false_positional` (no fit). Python `baseline_pandas.py` verified on non-yanked `pandas 2.2.3` / `NumPy 2.3.5` (and archived on `pandas 2.3.3` / `NumPy 2.4.0`), matching 14,599/14,599 rows. Local `expression.intake` v1 across 8 controls (zero hosted jobs, `type` mapped to `batch`, `allow_fractional_counts: false`, `sex_column` omitted): **5 cleanly completed controls, 1 completed with a blocking design finding (`confounded`, Cramér's V 1.0000, 2 empty cells), and 2 stopped at inspection (`duplicate`, `missing`, reconciliation N/A)**.

## Offline Verification Commands (Zero Network or Credentials)

```sh
python -B verify.py --manifest
python -B test_controls.py
python -B test_reorder.py
python -B check_sheet.py examples/pasilla_counts_header.tsv examples/reordered.tsv
python -B reorder_sheet.py examples/pasilla_counts_header.tsv examples/reordered.tsv aligned.tsv
python -B check_sheet.py examples/neutral_counts_header.tsv examples/neutral_one_exchange.tsv --reference examples/neutral_keyed.tsv
python -B design_check.py examples/confounded.tsv treated untreated
```

Optional source reconstruction after fetching pinned upstream files:

```sh
python -B fetch_pasilla.py --replay
python -B check_sample_sheet_claims.py raw rebuilt
python -B verify_shortlist.py raw rebuilt
python -B check_bounds.py raw
python -B verify.py --require-raw
python -B baseline_pandas.py
Rscript baseline.R raw r_results --require-deseq2
python -B verify.py --r-results r_results
```

## Public Lixiviant Workflows

Before submitting custom count tables, inspect the published schema via `GET /v1/workflows/expression.intake` or `@lixiviant/mcp` (https://lixiviant.ai/docs/mcp/) and request a deterministic upfront quote (https://lixiviant.ai/docs/quotes/):

1. **`expression.intake`** (1 credit): https://lixiviant.ai/docs/modules/expression/intake/ (validates raw or tximport expected count matrices up to 2,048 observations by 65,536 genes, checks alignment, zero-variance/hygiene ledgers, and technical design summaries including Cramér's V confounding, and emits canonical tables, the decision summary, and `SUMMARY.md`).

## Guardrails for Downstream Agents

- Never call the 284-gene shortlist drops or 6,912/8,148 reversals DESeq2 significant genes or empirical error frequencies, and never use a 2-record claim check to authorize fitting a differential model on an unresolved sheet.
- Stop on even 1 unresolved conflict against an independent upstream manifest; always label `examples/neutral_keyed.tsv` a simulated answer key.
- Never claim `expression.intake` or DESeq2 authenticates pre-upload treatment swaps with valid IDs; never describe the 8 local `expression.intake` controls as all byte-reconciled (2 stopped at inspection).
- Never claim `design_check.py` outputs arbitrary multi-batch cut counts (it reports minimum row loss and individually critical batches; `replay.py` computes arbitrary batch cuts), and clarify 1,595 counts evaluative rank calls in `verify.py`.
- Never describe Quartet reference-material repeats (45 to 90 rows) as independent biological donors or present structural estimability cuts as statistical power or replication guidance; clarify `Split + D6` breaks on losing the 5 `D5` or 5 `M8` batches.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/rna-seq-sample-sheet-deseq2/
- **Lixiviant Workflows:**
  - `expression.intake` (1 credit): https://lixiviant.ai/docs/modules/expression/intake/
- **Platform Guides & Related Analyses:** Workflows (https://lixiviant.ai/workflows), Inputs (https://lixiviant.ai/docs/inputs/), Quotes (https://lixiviant.ai/docs/quotes/), Results (https://lixiviant.ai/docs/results/), MCP (https://lixiviant.ai/docs/mcp/), Airway Paired Donors (https://lixiviant.ai/analyses/airway-paired-donors/), Paired-Donor BH Fragility (https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/), MC38 Tumor Origins (https://lixiviant.ai/analyses/mc38-tumor-origins/)
- **Upstream Baseline Tools & Methods:**
  - DESeq2 1.54.1 & Vignette (R 4.6.2, SummarizedExperiment 1.44.0): https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#count-matrix-input (Love et al. 2014, DOI https://doi.org/10.1186/s13059-014-0550-8)
  - pandas 2.2.3 (`pandas.merge`): https://pandas.pydata.org/docs/reference/api/pandas.merge.html and NumPy 2.3.5 (https://numpy.org/)
- **Primary Datasets & Licenses:**
  - Brooks et al. (2011), seven-library pasilla example from GEO GSE18508 (DOI https://doi.org/10.1101/gr.108662.110, PMID 20921232) via Huber & Reyes `bioc/pasilla` v1.43.0 (https://github.com/bioc/pasilla/tree/87f44574a7dfebb18c02655bb60571bf7334edba, LGPL https://www.gnu.org/licenses/lgpl-3.0.html)
  - Yu et al. (2023), Quartet reference-material design allocations (DOI https://doi.org/10.1186/s13059-023-03047-z, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/)
