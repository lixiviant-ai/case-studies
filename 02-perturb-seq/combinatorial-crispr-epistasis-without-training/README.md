# Isolating True Genetic Epistasis in Double-CRISPR Perturb-seq Without Training a Neural Model

Companion verification kit for the Lixiviant analysis at https://lixiviant.ai/analyses/combinatorial-crispr-epistasis-without-training/.

## Quick Verification (< 1 second, Python 3 stdlib only)

```bash
python3 verify_norman_epistasis.py
```

`verify_norman_epistasis.py` requires **zero external packages** and independently verifies every quantitative claim directly from `inputs/state_counts.tsv`, `inputs/requests/*.json`, and `results/*.csv`:

1. **Single-batch raw-count request parity:** All 4 public `perturb.compose-stationary.v1` request payloads (131 all-doubles batch, 119 pre-declared `N_min >= 100` batch, 17 four-cut nested resolution queries, and the 4-way disjoint 11,855-cell hypergeometric control split of 2,964 / 2,964 / 2,964 / 2,963 cells) match the frozen 237 x 12 integer count table (111,445 K562 cells) in `inputs/state_counts.tsv`.
2. **Matched simplex validity & raw vs. Laplace +1 parity:** Across the 119 pre-declared pairs (`N_min >= 100`), Raw Linear addition violates [0, 1] on 107/119 (89.9%, including 127.3% on `CEBPE+CEBPA` and 102.8% on `CEBPE+CEBPB`; 119/131 = 90.8% across all doubles, 3 above 100%). On Laplace +1 smoothed point laws, Lixiviant returns valid stationary distributions on 111/119 (93.3%, 0/111 violations vs. 99/111 for Raw Linear; 123/131 across all doubles, 0/123 vs. 111/123) and flags 8/119 non-law pairs upfront (all 8/8 refuted on simplex faces in common-generator auditing vs. 7/7 valid pairs supported; 6/8 carry strong wet-lab growth epistasis `|e-map| >= 3.78`). On the 22/119 pairs where raw unsmoothed point laws stay nonnegative, Lixiviant (0.191) and Clipped Linear (0.193) are statistically tied (two-sided Wilcoxon p = 0.85; 23/131: 0.202 vs. 0.193, p = 0.96).
3. **Zero-training accuracy & orthogonal growth validation:** Across the 111 Laplace +1 matched pairs, Lixiviant lowers median Total Variation error (0.177) relative to Clipped Linear (0.219, 72/111), Softmax/CLR (0.226, 76/111), and Raw Linear (0.246, 79/111; two-sided paired Wilcoxon p <= 1.03e-4; all 123 matched doubles: 0.180 vs. 0.213 / 0.218 / 0.241, p <= 2.18e-4). On low-GI non-interacting pairs (N = 24), Lixiviant cuts median TV in half (0.115 vs. 0.226 / 0.291 / 0.251, two-sided p <= 5.0e-4; N = 29 in all doubles: 0.141 vs. 0.213 / 0.257 / 0.250, p <= 8.9e-4). Lixiviant residuals track Norman et al.'s independent pooled-growth `|e-map|` (Spearman rho = +0.354, p = 2.4e-4, N = 103; all doubles rho = +0.310, p = 8.3e-4, N = 113), whereas all three baselines sit near zero.
4. **Raw-count Wilson-Goodman boxes, fitness triage & four-cut resolution invariance:** Single-batch raw-count Wilson-Goodman boxes (alpha = 0.05) close 118/119 (99.2%: covering all 72/72 = 100% shared-source pairs where distinct-source-only uniform bands cannot apply, and 46/47 distinct leaving `LHX1+ELMSAN1`) and 130/131 (99.2%: 78/78 shared, 52/53 distinct; 0/12 false calls on `N_AB < 100`). Sweeping `max_log_growth_shift` (rho = 0, 0.1, 0.2, 0.5) narrows 16 -> 13 -> 9 -> 4 fitness-robust canonical interactions (`DUSP9+MAPK1`, `DUSP9+KLF1`, `IGDCC3+MAPK1`, `MAPK1+PRTG`; `DUSP9+KLF1` is the sole survivor under global batch FWER and per-combination Bernstein boxes), all 4/4 (9/9 at rho = 0.2) invariant across four nested state cuts (12 -> 9 -> 8 -> 7, `cut_7_prog_stress != cut_8_prog_all` on 17/17 queries). Shared-source synergies (`CBL+CNN1`, `DUSP9+SNAI1`, `FOXA1+FOXF1`) exceed nominal predictions (+15.5 to +34.2 pp) yet overlap finite-sample count boxes at Norman's sequencing depth, and 9/9 negative/null controls (2 hypergeometric splits + 3 near-zero + 4 saturating paralogs) stay additive-consistent.

## Contents

| Path | Description |
| --- | --- |
| `verify_norman_epistasis.py` | Zero-dependency Python 3 verifier (<1s) checking all 4 requests, CTMC laws, TV parity, Wilcoxon/Spearman metrics, fitness sweep, 4-cut invariance, and 9 controls |
| `README.md` | Overview, quick verification command, and live workflow/tool backlinks |
| `AGENTS.md` | Agent decision rules for auditing combinatorial CRISPR Perturb-seq epistasis |
| `SKILL.md` | Step-by-step reusable checklist for running and auditing `perturb.compose-stationary.v1` |
| `DATA_PROVENANCE.md` | Dataset provenance (`CC BY 4.0`), zero-leakage 12-state atlas construction, and parity notes |
| `citations_verified.json` | Crossref-verified DOIs and full author lists for all 10 cited papers |
| `upstream_versions.json` | Verified upstream versions (`Scanpy 1.13.1`, `pertpy 1.6.0`, `AnnData 0.14.0`, `cell-gears 0.1.2`, `cpa-tools 0.8.8`, `scgpt 0.2.4`, `Geneformer V2-104M`) |
| `sha256_manifest.json` | SHA-256 digests for all public companion files and upstream MD5/SHA-256 checksums |
| `inputs/state_counts.tsv` | Frozen 237 x 12 integer cell counts (111,445 cells: control, 105 singles, 131 doubles) |
| `inputs/requests/*.json` | 4 documented public `perturb.compose-stationary.v1` batch, resolution, and hypergeometric-null payloads |
| `results/norman_double_crispr_comparison.csv` | Per-pair x per-state predictions and Wilson-Goodman/fitness bounds across all 131 doubles (1,572 rows) |
| `results/norman_pair_summary.csv` | Pair-level metrics across all 131 doubles (119 cohort flag, unsmoothed & Laplace TV, fitness verdicts, Norman `e-map`) |
| `results/count_box_methods_and_fitness_sweep.csv` | Closure and fitness triage sweep across Wilson-Goodman, Bernstein, global FWER, and overdispersion = 2 (119 & 131) |
| `results/band_radius_sizing_119.csv` | Uniform simultaneous-band closure and direction-resolution curve (r = 0.05 to 0.01) across all 119 pairs |
| `results/resolution_and_controls_audit.csv` | Four-cut nested resolution audit (17 queries), common-generator audit (15 pairs), and 9 negative/null controls |
| `figures/` | Dark-plate PNGs, path-outlined SVGs, JSON manifests (`audit == []`), `lixfig.py`, `render_figures.py`, and figure `README.md` |

## Minimal API Request Parameters (`perturb.compose-stationary.v1`)

Full schema-compliant runnable payloads are provided in `inputs/requests/norman_119_batch_wilson_goodman_fit050.json` and `inputs/requests/norman_131_batch_wilson_goodman_fit020.json`; key raw-count Wilson-Goodman and fitness-sensitivity parameters:

```json
{
  "model": "disjoint_single_source_additive_ctmc",
  "states": ["Progenitor_G1", "Progenitor_S", "Granulocytic_MAPK", "..."],
  "baseline_counts": [2777, 2544, 96, "..."],
  "guide_library": {
    "DUSP9": { "source": 1, "counts": [153, 85, 4, "..."] },
    "MAPK1": { "source": 0, "counts": [105, 59, 407, "..."] }
  },
  "combinations": [
    { "id": "DUSP9_MAPK1", "guides": ["DUSP9", "MAPK1"], "observed_counts": [49, 14, 4, "..."] }
  ],
  "fitness_sensitivity": { "max_log_growth_shift": "1/2" },
  "law_assurance": {
    "kind": "multinomial_count_boxes",
    "method": "wilson_goodman",
    "alpha": "1/20",
    "overdispersion": 1,
    "per_combination_family": true
  }
}
```

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/combinatorial-crispr-epistasis-without-training/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/02-perturb-seq/combinatorial-crispr-epistasis-without-training
- **Lixiviant Workflows & Platform:**
  - `perturb.compose-stationary.v1`: https://lixiviant.ai/docs/modules/perturb-seq/compose-stationary/
  - `perturb.plan-assay.v1`: https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/
  - Workflow Catalog: https://lixiviant.ai/workflows
  - MCP Integration (`@lixiviant/mcp`): https://lixiviant.ai/mcp
- **Upstream Baseline Tools:** `Scanpy` 1.13.1 (https://github.com/scverse/scanpy), `pertpy` 1.6.0 (https://github.com/scverse/pertpy), `AnnData` 0.14.0 (https://github.com/scverse/anndata), `GEARS` / `cell-gears` 0.1.2 (https://github.com/snap-stanford/GEARS), `CPA` / `cpa-tools` 0.8.8 (https://github.com/theislab/cpa), `scGPT` 0.2.4 (https://github.com/bowang-lab/scGPT), `Geneformer` `V2-104M` (https://huggingface.co/ctheodoris/Geneformer)
- **Primary Dataset & License:** Norman et al. (*Science* 2019, `GSE133344`, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344, DOI https://doi.org/10.1126/science.aax4438; `Perturbseq_GI` https://github.com/thomasmaxwellnorman/Perturbseq_GI); scPerturb harmonized release (Peidli et al., *Nature Methods* 2024, Zenodo 13350497 https://zenodo.org/records/13350497, DOI https://doi.org/10.1038/s41592-023-02144-y, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
