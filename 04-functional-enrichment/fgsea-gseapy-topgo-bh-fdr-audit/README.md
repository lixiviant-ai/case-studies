# `fgsea`, `GSEApy`, and `topGO` Under 5% BH FDR — Companion Verification Package

**Series:** Airway Audit Series — Part 2 ([Part 1: Identifier-Mapping Enrichment Flips](https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/))  
**Dataset:** Himes et al. (2014) human airway smooth muscle dexamethasone RNA-seq (`GSE52778`, Bioconductor `airway`, CC BY 4.0)  
**Libraries:** MSigDB `2026.2.Hs` `C2:CP:PID` (176 pathways, size 15–500, CC BY 4.0) · Bioconductor 3.24 `GO.db` 3.24.0 + `org.Hs.eg.db` 3.24.6 (`GO:CC`, 661 terms, size 10–200, 493 child-to-parent edges)  
**Lixiviant Workflows:** [`functional.gsea-certified.v2`](https://lixiviant.ai/docs/modules/functional/gsea-certified/), [`functional.rotation-pathways.v1`](https://lixiviant.ai/docs/modules/functional/rotation-pathways/), and [`functional.ora_conditional_dag.launch_v2`](https://lixiviant.ai/docs/modules/functional/ora-conditional-dag/) · [Read the full analysis](https://lixiviant.ai/analyses/fgsea-gseapy-topgo-bh-fdr-audit/)

## Quick Verification (Standalone Python)

Run the standalone offline verifier against the frozen public inputs in `inputs/` and sanitized result tables in `results/` (requires only `numpy`, `scipy`, and `pandas`):

```bash
python 04_verify_gsea_topgo_claims.py
```

This independently verifies:
1. Exact unweighted Kolmogorov–Smirnov enrichment scores (`weight = 0`) on the 13,837-gene 1-to-1 airway ranking (`PID_S1P_S1P2_PATHWAY`: `ES = +0.328356`; `PID_FRA_PATHWAY`: `ES = -0.266156`), plus the two-decimal-place tie-block ES bracket for `PID_S1P_S1P2_PATHWAY` (`+0.327271` to `+0.329225` across the 28-gene `GNA13` tie block at `Wald = 0.56`).
2. 50-seed flip counts across the 176 MSigDB `2026.2.Hs` `C2:CP:PID` pathways for `fgseaSimple` (1k: 24 flips), `GSEApy` (1k, BH: 18 flips; native pooled-NES FDR: 4 flips), `fgseaMultilevel` (1k: 11 flips), and `fgseaMultilevel` (10k: 7 flips), versus Lixiviant's deterministic calls (59 BH, 34 arbitrary-dependence BY; 0 seed flips).
3. Shared-seed Monte Carlo correlation between biologically disjoint same-size pathways in `fgseaMultilevel` (1k): `PID_IL3_PATHWAY` vs. `PID_S1P_S1P2_PATHWAY` (both 21 genes, 0 shared genes, `r = +0.9629`) and `PID_FRA_PATHWAY` vs. `PID_MAPK_TRK_PATHWAY` (both 32 genes, 0 shared genes, `r = +0.9053`).
4. Exact hypergeometric child-elimination shifts on the 661-term `GO:CC` graph (`GO:0005604` *basement membrane*: 119 genes / 67 DEGs, `classic p = 4.38e-10` → 37 residual genes / 22 DEGs after removing child `GO:0140139`, `elim p = 1.01e-4`, over 230,000× shift—yet still passing naive `elim + BH = 0.0061` and `weight01 + BH = 0.0067` while not retained under ontology-aware 5% control), plus the `GO:0140151` rescue (dropped by `topGO` to `elim p = 0.0746` / `weight01 p = 1.00`, retained by Lixiviant).

## Full Baseline Reproduction (R and Python)

- `python 01_prepare_airway_inputs.py` — Checks frozen input sizes and SHA-256 digests.
- `Rscript 02_run_fgsea_seed_sweep.R` — Re-runs all 50 seeds (`1..50`) in `fgsea` (`fgseaSimple` 1k, `fgseaMultilevel` 1k and 10k, both `gseaParam = 0` and `gseaParam = 1`).
- `python 02_run_gsea_seed_sweep.py --weight 0.0 --nperm 1000 --seeds 50` — Re-runs the 50-seed `GSEApy` prerank sweep (pass `--weight 1.0` for default weighted GSEA).
- `Rscript 03_run_topgo_baselines.R` — Re-runs `topGO` (`classic`, `elim`, `weight01`) on `GO:CC` (size 10–200, `padj < 0.05`).
- `python figures/make_figures.py` — Regenerates the dark-plate figures in `figures/` directly from `results/` (set `LIXFIG_DIR` to your `lixfig.py` theme directory).

## Key Measured Results

### Part A — Preranked GSEA on MSigDB `2026.2.Hs` `C2:CP:PID` (176 Pathways, 50 Seeds, Unweighted `weight = 0` Parity)

| Pipeline | Calls/seed | Flipping pathways | Distinct call lists (of 50) | `PID_FRA_PATHWAY` (exact `q = 0.0510`) | `PID_S1P_S1P2_PATHWAY` (exact `q = 0.0486`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `fgseaSimple` (1k) | 42–63 | **24** (4 FP, 20 FN) | 48 | Falsely passes 13/50 | Missed 34/50 |
| `GSEApy` (1k, native `FDR q-val`) | 57–60 | **4** (2 FP, 2 FN) | 8 | Never passes | Missed 1/50 |
| `GSEApy` (1k, BH on `NOM p-val`) | 53–62 | **18** (4 FP, 14 FN) | 44 | Falsely passes 17/50 | Missed 24/50 |
| `fgseaMultilevel` (1k) | 54–62 | **11** (4 FP, 7 FN) | 40 | Falsely passes 23/50 | Missed 19/50 |
| `fgseaMultilevel` (10k) | 54–61 | **7** (2 FP, 5 FN) | 14 | Falsely passes 13/50 | Missed 21/50 |
| **Lixiviant `functional.gsea-certified.v2` (BH 5%)** | **59 (fixed)** | **0** | **1** | **Not significant** (`0.0510`) | **Significant** (`0.0486`) |
| **Lixiviant `functional.gsea-certified.v2` (BY 5%)** | **34 (fixed)** | **0** | **1** | **Not significant** | **Not significant** (25 BH-only fail BY) |

*(Under default weighted GSEA `weight = 1` / `gseaParam = 1` across 50 seeds: `fgseaSimple` 1k swings 0–8 calls/seed with 8 flips and 0 stable calls; `fgseaMultilevel` flips 6 at 1k and 3 at 10k; `GSEApy` 1k swings 3–7 calls/seed with 4 flips under native `FDR q-val` and 2–10 calls/seed with 18 flips and 0 stable calls under BH on `NOM p-val`.)*

### Part B — Gene Ontology DAG Enrichment on `GO:CC` (661 Terms, 493 Edges, `padj < 0.05`)

| Method | Terms reported | Retained (Lixiviant 5% DAG) | Not retained |
| :--- | :---: | :---: | :---: |
| `topGO classic` + BH < 0.05 | 49 | 10 of 10 | **39 (79.6%)** |
| `topGO weight01` (unadjusted `p < 0.01`) | 36 | 9 of 10 (misses `GO:0140151`) | **27 (75.0%)** |
| `topGO elim` (unadjusted `p < 0.01`) | 35 | 9 of 10 (misses `GO:0140151`) | **26 (74.3%)** |
| `topGO elim` + naive BH < 0.05 | 23 | 9 of 10 (misses `GO:0140151`) | **14 (60.9%)** |
| `topGO weight01` + naive BH < 0.05 | 21 | 9 of 10 (misses `GO:0140151`) | **12 (57.1%)** |
| **Lixiviant `functional.ora_conditional_dag.launch_v2` (5%)** | **10** | **10 of 10** | **0 (0.0%)** |

## Repository Contents

- `inputs/`: Frozen 1-to-1 airway ranked table, MSigDB `2026.2.Hs` `C2:CP:PID` GMT, and `GO:CC` (size 10–200) gene sets, edges, universe, and query lists.
- `results/sanitized_gsea_comparison.csv`: All 176 PID pathways comparing 50-seed `fgsea`/`GSEApy` pass rates and ranges against Lixiviant deterministic BH and BY decisions.
- `results/pid_50seed_boundary_spread.csv`: Per-seed `pval` and `padj` across 50 seeds for the 11 `fgseaMultilevel` (1k) boundary pathways.
- `results/sanitized_topgo_comparison.csv`: All 661 `GO:CC` terms comparing `topGO` (`classic`, `elim`, `weight01`, raw and naive BH) against Lixiviant's conditional DAG decisions.
- `figures/`: Publication dark-plate figures (`gsea_topgo_audit_2panel.{png,svg,json}` and `gsea_seed_spread_detail.{png,svg,json}`) plus `make_figures.py`.
- `DATA_PROVENANCE.md`, `AGENTS.md`, `SKILL.md`: Complete data licensing, provenance hashes, and agent verification guidance.
