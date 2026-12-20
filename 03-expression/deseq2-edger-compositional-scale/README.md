# Compositional Scale Normalization Audit: Default `DESeq2` & `edgeR` vs. Pre-Lysis ERCC Spike-Ins (`GSE155000`)

Companion reproduction repository for the Lixiviant analysis:
**[https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/](https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/)**  
**Live Lixiviant Workflow:** [`expression.audit.bulk`](https://lixiviant.ai/docs/modules/expression/audit-bulk/)

## Question Answered

When a perturbation changes total mRNA per cell, default `DESeq2` median-of-ratios and `edgeR` TMM work as documented under their equal-RNA premise—centering the median gene near zero fold change—while silently assigning `padj < 0.05` calls in both directions. On open human neuroblastoma bulk RNA-seq with verified pre-lysis cell-number ERCC spike-in controls (**Zimmerman et al., *Science Advances* 2021, `GSE155000`**), we measure:

1. How many default `DESeq2 1.54.1` and `edgeR 5.0.0` TMM calls invert biological sign relative to each tool's own pre-lysis ERCC calibration.
2. Whether built-in zero-shift controls in the same experiment (`BE2C`, `NBL-S`) show zero sign flips—confirming `DESeq2` and `edgeR` perform accurately whenever total RNA per cell stays stable.
3. How accurately an unanchored `±2×` scale audit in `expression.audit.bulk` triages inverted calls versus sign-locked drivers without seeing a single ERCC count, and what happens when observed biological-replicate ERCC scatter (`±0.36 log₂`) is propagated forward.
4. How supplying pre-lysis ERCCs directly to `expression.audit.bulk`'s `anchors` input auto-calibrates the exposure horizon—catching 100% (`3,662/3,662`) of `NGP` inversions while nearly tripling locked-in calls on zero-shift control `BE2C` (`2,285 → 6,558`, 0 flips)—and why post-extraction equal-RNA ERCCs cannot recover per-cell scale.

## Headline Results (`GSE155000`, `5 µM` ATRA vs. `DMSO`, 6 days, `n = 3` per arm, `BH < 0.05`)

| Cell Line | Tested Genes | Detected ERCCs | Global mRNA Shift (ERCC) | Default `DESeq2` (Up / Down) | Default `edgeR` TMM (Up / Down) | Pre-Lysis ERCC `DESeq2` (Up / Down) | `DESeq2` Flips vs. ERCC `DESeq2` (Both Sig.) | `edgeR` Flips vs. ERCC `edgeR` (Both Sig.) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`NGP`** (*MYCN*-amp) | 13,694 | 21 (`21/21 < 0`) | **0.359× (`−1.48 log₂`)** | 10,545 (5,311 / 5,234) | 11,129 (5,694 / 5,435) | 12,220 (1,088 / 11,132) | **3,662 (2,917)** | **4,043 (3,295)** |
| **`BE2C`** (zero-shift control) | 13,478 | 24 | 0.958× (`−0.06 log₂`) | 10,033 (5,053 / 4,980) | 10,824 (5,510 / 5,314) | 9,367 (4,349 / 5,018) | **0 (0)** | **0 (0)** |
| **`NBL-S`** (ATRA-resistant) | 13,982 | 31 | 0.952× (`−0.07 log₂`) | 6,581 (3,406 / 3,175) | 7,721 (3,948 / 3,773) | 6,541 (2,531 / 4,010) | **0 (0)** | **0 (0)** |

*Note:* ERCC-calibrated `edgeR` totals are `12,427` (`1,168` up / `11,259` down) in `NGP`, `9,776` (`4,566` / `5,210`) in `BE2C`, and `7,589` (`2,979` / `4,610`) in `NBL-S`.

* **Spotlight sign inversions in `NGP` (default `DESeq2` & `edgeR` UP → pre-lysis ERCC DOWN):** `EEF1A1` (`+0.62` → `−0.84`), `TP53` (`+0.60` → `−0.86`), `BRD4` (`+0.56` → `−0.91`), `EP300` (`+0.51` → `−0.96`), `RPL3` (`+0.50` → `−0.96`), and `B2M` (`+0.24` → `−1.23`). All six stay strictly negative across the observed biological-replicate ERCC 95% confidence interval (`±0.36 log₂`).
* **Housekeeping controls collapse:** `ACTB` (`−1.54 log₂`), `RPLP0` (`−1.69 log₂`), `GAPDH` (`−2.32 log₂`), and `HPRT1` (`−3.72 log₂`) all drop `2.9×–13.1×` per cell.
* **Honest unanchored `±2×` triage:** Without seeing any ERCC counts, evaluating `±2×` global scale shifts flags **`7,608` of `10,545` default `DESeq2` calls (`72.1%`)**—catching **`94.0%`** of all 3,662 inverted calls (**`99.5%`** of the 2,917 both-significant inversions)—while keeping **`2,937` calls (`27.9%`, including `CRABP2`, `FN1`, `MYCN`, and `PHOX2B`; `92.5%` same-sign under ERCC)** sign-locked.
* **ERCC scatter transparency:** Propagating observed biological-replicate ERCC scatter (`±0.36 log₂`) leaves **`1,161` of `12,220`** ERCC-calibrated `NGP` calls (`9.5%`, including `RARA`, default `+1.95` → ERCC `+0.49`, `max padj = 0.379`) losing BH significance while settling **`2,160` of `2,917`** (`74.0%`) both-significant inversions strictly downward.
* **Direct Wave 2 `expression.audit.bulk` audit across all three cell lines:** Without ERCCs (`±2×` horizon), `expression.audit.bulk` flags **`7,511` of `10,545` default `DESeq2` calls** (`99.3%` of both-significant inversions; `3,032` four-model hits locked in), matching the `7,608` / `99.5%` direct `DESeq2` sweep. Supplying each line's pre-lysis ERCCs as `anchors` automatically widens `NGP`'s horizon to **`2.26 log₂`**—catching **`100%` (`3,662/3,662`)** of inversions plus `RARA`, leaving `828` four-model hits at `100%` same-sign accuracy—while tightening `BE2C` (`0.32 log₂`) and `NBL-S` (`0.49 log₂`) to unlock **`6,558`** (`2.9×`) and **`1,383`** (`2.5×`) locked-in calls with **`0` flips**.

## Quick Verification (5 Seconds, Standard Library Python Only)

```bash
python scripts/03_verify_flip_independently.py
```

No R installation, Bioconductor packages, or Lixiviant API key are required. The script reads `results/ngp_spotlight_and_ercc_counts.csv` and `results/summary_metrics.json`, independently recomputes pre-lysis ERCC median-of-ratios size factors, verifies the `0.3592×` (`−1.477 log₂`) global shift and `±0.362 log₂` replicate 95% confidence interval, and checks every spotlight sign inversion.

## Full End-to-End Reproduction (`R 4.6.2`, `DESeq2 1.54.1`, `edgeR 5.0.0`)

```bash
# 1. Fetch and SHA-256 verify all 18 official NCBI GEO GSE155000 raw htseq-count files
python scripts/01_fetch_gse155000.py

# 2. Reproduce default DESeq2, default edgeR TMM, and pre-lysis ERCC DESeq2/edgeR across NGP, NBL-S, BE2C
Rscript scripts/02_run_baseline.R

# 3. Re-render both dark-plate figures
python figures/make_figures.py
```

## Repository Contents

* `scripts/01_fetch_gse155000.py` — Downloads all 18 official NCBI GEO `GSE155000` count files and verifies SHA-256 digests.
* `scripts/02_run_baseline.R` — Reproduces `DESeq2 1.54.1` and `edgeR 5.0.0` (default vs. pre-lysis ERCC) across all three neuroblastoma cell lines.
* `scripts/03_verify_flip_independently.py` — 5-second standalone zero-dependency verification script.
* `results/summary_metrics.json` — Complete sanitized quantitative summary across `GSE155000` (`NGP`, `BE2C`, and `NBL-S`) and `expression.audit.bulk`.
* `results/spotlight_genes.csv` — Per-gene default, `edgeR`, `±2×` sensitivity, pre-lysis ERCC, and ERCC 95% CI numbers for 14 spotlight genes.
* `results/ngp_ercc_controls.csv` & `results/ercc_all_lines_shifts.csv` — Per-transcript pre-lysis ERCC measurements across `NGP`, `BE2C`, and `NBL-S`.
* `results/ngp_spotlight_and_ercc_counts.csv` — Compact 36-row raw integer count excerpt for instant offline verification.
* `results/gse155000_sha256.json` — SHA-256 manifest for all 18 official NCBI GEO files.
* `figures/make_figures.py` — Deterministic figure rendering script producing both `1600×900` and `1600×1600` PNGs.
* `DATA_PROVENANCE.md` — Full citation, license, protocol verification, and accession ledger.
* `AGENTS.md` & `SKILL.md` — Agent instructions and reusable audit procedure.
