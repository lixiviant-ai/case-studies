# PyDESeq2 Dispersion-Boundary and Adaptive Cauchy Shrinkage Audit

Companion verification repository for the Lixiviant analysis:
**https://lixiviant.ai/analyses/pydeseq2-dispersion-boundary-shrinkage-audit/**

## What This Repository Verifies

Default `PyDESeq2` (`v0.7.0`, Python 3.12+) bulk RNA-seq pipelines maximize two non-trivial gene-wise objectives with bounded local `L-BFGS-B`: Cox–Reid / MAP negative-binomial dispersion estimation (`fit_alpha_mle`) and heavy-tailed adaptive Cauchy (`apeGLM`) log fold-change shrinkage (`lfc_shrink(adapt=True)`). Across three open public RNA-seq benchmarks—human paired airway smooth muscle (`GSE52778`, Himes et al. 2014), *Drosophila* S2 RNAi (`GSE18508`, Brooks et al. 2011), and mouse striatum (`SRP004777`, Bottomly et al. 2011)—local stopping produces two concrete, reproducible discrepancies under the exact negative-binomial equations `PyDESeq2` itself declares:

1. **Genewise boundary lock-in at `1e-08` with `converged=True`:** Starting `L-BFGS-B` at `log(1e-08)` scales the log-space derivative by `alpha = 1e-08`, causing `L-BFGS-B` to exit as converged on 3,996 of 16,139 genes in `airway` (24.8%), 1,471 of 9,921 in `pasilla` (14.8%), and 1,144 of 11,870 in `Bottomly` (9.6%) despite strictly higher interior Cox–Reid optima (e.g., `ARHGEF40` at `1.56e-02`, `Delta = +23.30`; `HSD11B2` at `5.43e-01`, `Delta = +4.28`). Because `fit_dispersion_prior()` excludes genes below `100 * min_disp = 1e-06`, this boundary pile-up shifts the shared prior variance (`0.250` to `0.657` in `airway`) and trend slope, flipping 1,149 BH `padj < 0.05` calls in `airway` (277 in `pasilla`, 91 in `Bottomly`).
2. **Bimodal adaptive Cauchy (`apeGLM`) local-mode traps:** Under the non-log-concave Cauchy prior, `lfc_shrink(adapt=True)` can report `converged=True` at a genuine near-zero stationary mode (`||grad|| <= 1e-06`) when a strictly higher global mode crosses `|shrunken log2FC| >= 1`. Crucially, `lfc_shrink()` leaves zero-null Wald `padj` untouched, so these traps silently discard `padj < 0.05` hits from standard `|shrunken log2FC| >= 1` filters and scramble ranked gene lists for GSEA—for example mouse **Lypd2** (`padj = 0.0094`, `+0.21` vs. global `+2.84`, `Delta = +1.11`, rank 2,460 to 82) and **Fgl1** (`padj = 0.0062`, `−0.16` vs. global `−5.21`, `Delta = +2.03`, rank 3,409 to 18) in `Bottomly` (9 of 10 trapped `padj < 0.05` genes cross `|LFC| = 1`), and **comm3** (`padj = 0.0242`, `−0.24` vs. global `−2.19`, `Delta = +0.52`, rank 1,563 to 35) and **CG18128** (`padj = 0.0201`, `−0.30` vs. global `−1.99`, `Delta = +0.49`) in `pasilla`.

*(Version note: `scverse/PyDESeq2` `0.6.0+` fixed a third legacy failure mode from `0.5.4` in which the `grid_fit_alpha` MAP fallback omitted the empirical-Bayes prior—producing `0` MAP prior-drop gaps in `0.7.0` and resolving `SNX1` in `airway` to `padj = 0.616` vs. `6.97e-05` in `0.5.4`. Teams running Python 3.11 containers pinned to `0.5.4` still encounter that legacy fallback, which `02_verify_objective_gap.py` also documents.)*

## Quick Verification (NumPy + SciPy Only)

Check every exact objective gap, dispersion ratio, and `|shrunken log2FC| >= 1` flip without installing `PyDESeq2` or R:

```bash
pip install numpy scipy
python 02_verify_objective_gap.py
```

`02_verify_objective_gap.py` reads the frozen public count vectors and design matrices in `results/spotlight_inputs.json`, evaluates `PyDESeq2`'s exact published negative-binomial Cox–Reid and adaptive Cauchy posterior equations at both the `PyDESeq2 0.7.0` return point and the global optimum, confirms that `SNX1`'s MAP dispersion is resolved in `0.7.0`, and verifies every reported objective gap and `|shrunken log2FC| >= 1` threshold flip.

## Full Baseline Reproduction (`PyDESeq2 0.7.0`, Python 3.12+)

To download the upstream Bioconductor (`airway` 1.30.0, `pasilla` 1.38.0) and ReCount (`Bottomly`) files from scratch, verify their SHA-256 hashes, and reproduce all three default `PyDESeq2 0.7.0` runs:

```bash
pip install -r requirements.txt
python 01_run_pydeseq2_baseline.py --data-dir ./public_data --out-dir ./baseline_out
```

## Repository Contents

- `01_run_pydeseq2_baseline.py` — Downloads public benchmarks, verifies SHA-256 hashes, runs default `PyDESeq2 0.7.0`.
- `02_verify_objective_gap.py` — Standalone `NumPy`/`SciPy` verifier checking exact objective gaps and threshold flips.
- `data/PROVENANCE.md` — Upstream URLs, licenses, DOIs, SHA-256 hashes, and pre-filtering rules.
- `results/benchmark_summary.csv` — Dataset-level summary across `airway`, `pasilla`, and `Bottomly` (`PyDESeq2 0.7.0`).
- `results/sanitized_comparison.csv` — Gene-level comparison table across spotlight genes.
- `results/spotlight_inputs.json` — Frozen public count vectors, size factors, design matrices, and `PyDESeq2 0.7.0` outputs for `02_verify_objective_gap.py`.
- `results/curve_data_arhgef40.csv`, `results/curve_data_lypd2.csv`, `results/lypd2_sample_counts.csv` — Exact tabular curve and count data backing the published figures.
- `figures/` — Published hero 2-panel plate (`pydeseq2_audit_2panel.png`), zoomed single-gene plate (`pydeseq2_cauchy_bimodal_square.png`), manifests, and rendering script.
- `AGENTS.md` / `SKILL.md` — Machine-readable guidance for computational-biology agents checking `PyDESeq2` outputs.

## Checking Your Own RNA-seq Count Matrix

To audit your own bulk RNA-seq counts and reported `PyDESeq2`, `DESeq2`, or `edgeR` table across four independent model families (NB Wald, NB LRT, edgeR-QL, limma-voom), leave-one-donor-out fragility, exposure-scale sensitivity, and composition confounding, see the public Lixiviant Expression workflows:
- `expression.audit.bulk` — Unified bulk differential expression audit ([docs](https://lixiviant.ai/docs/modules/expression/audit-bulk/))
- `expression.complete.bulk` — Multi-covariate bulk differential expression ([docs](https://lixiviant.ai/docs/modules/expression/complete-bulk/))
