# Can I trust my RNA-seq sample sheet before running DESeq2?

Reproducible companion repository for [Can I trust my RNA-seq sample sheet before running DESeq2?](https://lixiviant.ai/analyses/rna-seq-sample-sheet-deseq2/).

In the seven-library *Drosophila melanogaster* `pasilla` example from GEO GSE18508 (Brooks et al. 2011; `bioc/pasilla` v1.43.0, LGPL; 14,599 genes, 8,148 retained at >=10 counts in >=3 libraries), exchanging two single-read labels (`L02` and `L03`) leaves every library ID, layout margin, uncorrected Cramér's V (1/6), and additive `~ type + condition` rank (3/3) intact. Yet of 284 initial twofold mean-CPM genes, 271 keep direction while only 26 keep both direction and twofold (46 genes in the freshly recomputed list, including 18 newcomers; 2,324 direction reversals across 8,148 genes). Across all 6 layout-preserving single exchanges, 0 of 284 hold direction and twofold across all 6 (265 ruled out by starting ratio alone; see [`Shortlist_Methods.md`](Shortlist_Methods.md)), whereas forcing 6-label positional alignment reverses 6,912 of 8,148 directions (147 twofold both ways; descriptive mean-CPM comparisons, not DESeq2 significance).

![Two panels on 284 initial >=2x mean-CPM genes in pasilla (7 libraries, 8,148 retained). Left: across 6 single swaps, 244 keep direction yet dip <2x, 36 reverse <2x, 4 reverse >=2x, and 0 hold >=2x in all 6 (265/284 ruled out by ratio). Right: L02/L03 keeps 26/284 (2,324 rev); positional keeps 0 (6,912 rev, 147 >=2x).](figures/rna-seq-sample-sheet-hero.png)

## Quick Start Offline (Zero Network or Credentials)

All core utilities run offline on Python 3.10+ standard library with zero third-party installs, accounts, or credentials; optional pinned package checks (`requirements.txt`: `pandas==2.2.3`, `numpy==2.3.5`, `matplotlib==3.10.8`, all non-yanked) require Python 3.11+ (tested on Python 3.13.5). We fetch the pinned source files on demand and verify their hashes. Two 1-line header-only demo files (`examples/pasilla_counts_header.tsv` and `examples/neutral_counts_header.tsv`, 0 count rows) let every header and reorder check run offline immediately.

1. **Order repair and simulated reference check (`check_sheet.py` and `reorder_sheet.py`):**
   ```sh
   python -B check_sheet.py examples/pasilla_counts_header.tsv examples/reordered.tsv
   python -B reorder_sheet.py examples/pasilla_counts_header.tsv examples/reordered.tsv aligned.tsv
   python -B check_sheet.py examples/pasilla_counts_header.tsv aligned.tsv
   python -B check_sheet.py examples/neutral_counts_header.tsv examples/neutral_one_exchange.tsv
   python -B check_sheet.py examples/neutral_counts_header.tsv examples/neutral_one_exchange.tsv --reference examples/neutral_keyed.tsv
   ```
   Command 1 exits 1 (`reorder_by_id`, 1-based row map 4, 5, 6, 7, 1, 2, 3); command 2 writes a verified new `aligned.tsv` without overwriting existing paths (`reorder_sheet.py` accepts uncompressed TSVs with 1 leading feature column); command 3 exits 0 (`aligned`). Command 4 exits 0 (`aligned`), while command 5 compares against the simulated answer key `examples/neutral_keyed.tsv` and exits 2 (`disputed_fields`: `L02` and `L03`). Stop on even 1 unresolved conflict in a live project.

2. **Offline consistency checks and unit tests (`verify.py`, `test_controls.py`, `test_reorder.py`):**
   ```sh
   python -B verify.py --manifest
   python -B test_controls.py
   python -B test_reorder.py
   ```
   `verify.py --manifest` checks every shipped SHA-256 digest in `SHA256SUMS.txt`, cross-checks all bundled `results/` and `shortlist_results/` tables (284 ordinary and 293 common-mix shortlist genes, `L02`/`L03` 26/245/11/2 split, `treated1 treated3` minimum 2-record confirmation for `FBgn0000071` >=2x, and 6,912/8,148 positional reversals), verifies all 128 confirmation-versus-estimability subsets, and runs all 1,595 evaluative rank calls across all 11 layouts (29 contrast rows) in `results/design.csv`. `test_controls.py` runs 8 control tests and `test_reorder.py` runs 5 reorder tests.

3. **Contrast estimability checks (`design_check.py`):**
   ```sh
   python -B design_check.py examples/keyed.tsv treated untreated
   python -B design_check.py examples/confounded.tsv treated untreated
   python -B design_check.py examples/add_2.csv D5 M8
   python -B design_check.py examples/new_double.csv D5 M8
   python -B design_check.py examples/two_new.csv D5 M8
   ```
   Read `estimable` directly (`estimable: false` is a meaningful diagnostic after exit code 0). `design_check.py` reports minimum row loss and individually critical batches, while `replay.py` separately computes arbitrary minimum whole-batch cuts across group partitions.

4. **Source reconstruction and optional baselines (with network access):**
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
   `fetch_pasilla.py` fetches the two pinned `bioc/pasilla` v1.43.0 files (`87f44574a7dfebb18c02655bb60571bf7334edba`) into `raw/` and verifies their SHA-256 hashes before replaying all 14,599 genes. `check_sample_sheet_claims.py`, `verify_shortlist.py`, and `check_bounds.py` independently recompute and cross-check all 7 `shortlist_results/` CSVs, the positional algebraic identity, and the tight 16/3 and 15/2 design bounds. See [`Reader_Report.md`](Reader_Report.md) for the blank intake record and [`figures/README.md`](figures/README.md) to redraw both dark-plate figures via `python -B render_figures.py`.

![Two bar panels on 9 Quartet-inspired reference-repeat layouts (45 to 90 repeats, not donors) showing minimum row and batch cuts before D5 vs. M8 breaks (0 = already unsupported). Top: full-rank add_2 breaks at 1 row or batch; split + D6 breaks at 5 D5 or M8 batches vs. 15 rows. Bottom: 6 new rows in 2 batches lift batch cut from 1 to 2.](figures/rna-seq-design-cuts-square.png)

## Local `expression.intake` Controls (Separate Layer)

The canonical article summarizes 8 local control runs of Lixiviant's [`expression.intake`](https://lixiviant.ai/docs/modules/expression/intake/) v1 workflow (`results/expression_intake_summary.csv`; zero hosted API jobs, zero credits spent, `type` mapped to `batch`, `allow_fractional_counts: false`, `sex_column` omitted): **5 cleanly completed controls, 1 completed with a blocking design finding, and 2 stopped at inspection**.

| Control cases | Local `expression.intake` outcome | Count entries matched | Zero-variance genes | Uncorrected Cramér's V (empty cells) |
| :--- | :--- | :--- | ---: | :--- |
| `keyed`, `reordered`, `neutral_keyed` | Completed clean | 102,193/102,193 | 2,240 | 0.1667 (1/6); 0 empty |
| `false_positional`, `neutral_one_exchange` | Completed clean (matched clean summary fields) | 102,193/102,193 | 2,240 | 0.1667 (1/6); 0 empty |
| `duplicate`, `missing` | Stopped at inspection (zero outputs written) | N/A (stopped at inspection) | Not run | Not run |
| `confounded` | Completed with blocking design finding | 58,396/58,396 | 2,712 (2,697 all-zero) | 1.0000; 2 empty |

Human-symbol QC markers (`mito`, `ribo`, `globin`, `XIST`/Y) do not apply to *Drosophila* `FBgn` identifiers. The companion scripts calculated the printed numeric ranks (3/3 vs. 2/3), shortlist ledgers, and Quartet cuts. See `quote.template.json` for a documented request payload template.

## Licenses

Lixiviant scripts, documentation, derived design allocations, and dark-plate graphics in this directory are licensed under the [MIT License](https://github.com/lixiviant-ai/case-studies/blob/main/LICENSE). Upstream *Drosophila* `pasilla` data (including the seven-library `FBgn0000071` extract in `results/focal.csv` and derived summary tables) originate from Brooks et al. (2011) and Wolfgang Huber and Alejandro Reyes (`bioc/pasilla` v1.43.0, LGPL). Quartet-inspired design allocations are adapted from Yu et al. (2023), licensed under CC BY 4.0 (zero Quartet counts used). See [`DATA_PROVENANCE.md`](DATA_PROVENANCE.md) for complete provenance and row counts.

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
