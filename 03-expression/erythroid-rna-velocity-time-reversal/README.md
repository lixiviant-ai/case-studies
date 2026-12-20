# Erythroid RNA Velocity Time-Reversal Audit (`expression.kinetics.velocity-audit`)

Companion data tables, figures, standalone Python 3 verifiers, and `scVelo` 0.3.4 baseline reproduction script for the Lixiviant analysis [**When RNA Velocity Runs Red-Blood-Cell Maturation Backwards in Time**](https://lixiviant.ai/analyses/erythroid-rna-velocity-time-reversal/).

## Quick 1-Second Verification (Zero External Dependencies)

```bash
python scripts/verify_erythroid_velocity_audit.py
python scripts/verify_erythroid_velocity_wave2.py
```

Using only the Python 3 standard library, the two verifiers independently check:

1. **All 9,815 mouse gastrulation erythroid cells (E7.0 to E8.5)** from Pijuan-Sala et al. (*Nature* 2019; `E-MTAB-6967` / `PRJEB28586` / `GSE87038`) and Barile et al. (*Genome Biology* 2021; `erythroid_lineage.h5ad`, `10.6084/m9.figshare.14465562`, `CC BY 4.0`):
   - Default `scVelo` 0.3.4 dynamical `latent_time` correlates negatively with physical embryonic harvest day (Spearman ρ = −0.8105 overall; −0.8097 across Erythroid1–3; −0.9357 against canonical Blood progenitors 1 → Erythroid3 order; 3,020 of 3,447 boundary cells, 87.6%, pointing backwards).
   - Restricting to high-confidence cells (`velocity_confidence >= 0.85`; 7,716 of 9,815 cells, 78.6%) keeps the reversal at ρ = −0.8134; restricting to `fit_likelihood >= 0.2` gives −0.8221, dropping 28 moment-rejected genes gives −0.8185, and dropping all 89 MURK genes leaves dynamical `latent_time` at −0.7994.
   - `scVelo` stochastic `velocity_pseudotime` reverses across Erythroid1–3 (ρ = −0.7732).
   - Canonical erythroid MURK genes rise sharply in raw spliced UMIs from E7.0 to E8.5 (`Smim1`: 0.51 → 9.02, 17.6×; `Hba-x`: 0.00 → 897.86; `Hbb-bh1`: 14.86 → 1,307.32, 88.0×) while receiving negative `scVelo` velocities.
2. **Full-atlas live audit (`expression.kinetics.velocity-audit` v2 on the 9,815 × 53,801 `.h5ad`):**
   - **Unanchored (blind to stage and cell type):** 569 of 569 velocity and MURK targets abstain as structurally aliased on the direct `.h5ad` run (0.0% false reversals, matching 569 of 569 inconclusive finite-sample raw-UMI checks); a separate zero-noise single-rate moment-cone screen (blind endpoints `max(0.01, q05)` and top-5% mean) rejects 28 of 569 genes, hitting MURK genes 3.5× more often (11 of 89 = 12.4% vs. 17 of 480 = 3.5%; odds ratio 3.84, two-sided Fisher's exact p = 0.00164).
   - **Chronologically anchored (E7.0 → E8.5 via `obs['stage']` or an identical external `cohorts` TSV):** confirms 16 of 569 targets (16/16 = 100% true upward sign; 14 MURK, 2 non-MURK; rescuing 9 `scVelo` dynamical reversals including `Smim1`, `Alad`, and `Cpox`) plus 188 multi-rate flags (39 of 89 MURK = 43.8% vs. 149 of 480 non-MURK = 31.0%; odds ratio 1.73, p = 0.0267; including `Hba-x`, `Hbb-bh1`, and `Klf1`) and 365 sparsity-limited loci; confirms 21 of 2,000 default full-atlas top expressed genes (21/21 = 100% true upward sign; 29 of 44 MURK = 65.9% vs. 554 of 1,956 non-MURK = 28.3% multi-rate flagged; 2.33×, odds ratio 4.89, p = 5.69 × 10⁻⁷), 23 of 5,000 top expressed genes, and 20 of 89 on the MURK panel (reflecting conservative family-size M scaling of the bounded-count directional intervals).
   - **Live permuted-stage null control (`cohorts` shuffled, `seed=20261220`):** 0 of 569 and 0 of 2,000 verified directional calls (0.0% false directional calls). At E7.0 n = 43 cells, the point-ratio multi-rate screen has a 20.4% (116 of 569; null MURK odds ratio 0.63, p = 0.154) and 18.1% (361 of 2,000; null MURK odds ratio 1.01, p = 1.00) null background rate.
3. **Exact ODE positive and negative controls:** verifies both the opposite-drift alias ($u = 1 + 0.01 s^2$ on $s \in [1, 2]$, forward $\gamma/\beta = 0.2$ vs. reversed $\gamma/\beta = 2.0$, both keeping $\alpha(t) > 0$) and the positive-cone control ($u = s^4$ on $s \in [1, 2]$, where any reverse traversal forces $\alpha(1) < -27.0 < 0$, confirming forward orientation +1), plus the stationary splicing-rank finding that one additional orthogonal observation restores operator rank.

## Contents

| Path | Description |
| --- | --- |
| `data/erythroid_569gene_velocity_audit.csv` | Per-gene blind audit table for all 569 velocity and MURK targets. |
| `data/erythroid_9815cell_stage_summary.csv` | Per-cell summary across all 9,815 cells (harvest stage, cell type, UMAP coordinates, `scVelo` outputs, and raw counts for `Smim1`, `Hba-x`, `Hbb-bh1`). |
| `data/erythroid_stage_progression_summary.csv` | Aggregated progression across all 7 physical embryonic stages (E7.0 through E8.5). |
| `data/velocity_alias_and_rank_controls.json` | Sanitized decimal summary of the ODE opposite-drift alias, positive-cone control, paired two-gene exponential alias (`Smim1`/`Hba-x`), stationary rank-repair result, `scVelo` baselines, and full-H5AD anchored summary. |
| `data/wave2_anchored_569_audit.csv` | Per-gene full-H5AD unanchored, E7.0–E8.5 stage-anchored, and permuted-stage null audit table for all 569 targets. |
| `data/wave2_anchored_2000_verified_genes.csv` | All 21 verified increasing genes from the default full-atlas top 2,000 expressed genes anchored run. |
| `data/wave2_anchored_summary.csv` | Run-level summary across unanchored, `obs['stage']`, external `cohorts` TSV, top 2,000, top 5,000, 89 MURK, and permuted-stage null configurations. |
| `figures/erythroid-velocity-hero.png` | 1600×900 dark-plate hero figure (UMAP reversal + blind audit breakdown). |
| `figures/erythroid-velocity-calibration.png` | 1600×1600 dark-plate calibration & showcase MURK figure (plus `.svg`, `.json` manifest, and `make_calibration_figure.py`). |
| `scripts/verify_erythroid_velocity_audit.py` | Pure Python 3 standard-library verifier for the blind audit, cell correlations, and ODE controls (< 1 s). |
| `scripts/verify_erythroid_velocity_wave2.py` | Pure Python 3 standard-library verifier for all full-H5AD anchored, top-2,000, and permuted-stage null checks (< 1 s). |
| `scripts/run_scvelo_baseline.py` | End-to-end `scVelo` 0.3.4 baseline reproduction script (requires `scvelo`, `scanpy`, `anndata`). |
| `AGENTS.md` | Agent workflow checklist for auditing RNA velocity pipelines. |
| `SKILL.md` | Reusable agent skill for RNA velocity identifiability and stage-anchored auditing. |
| `DATA_PROVENANCE.md` | Dataset licensing, SHA-256 checksums, lossless CSR canonicalization notes, and verified citations. |

## Reproducing the Full `scVelo` Baseline

To rerun `scVelo` (`stochastic` and `dynamical` modes) from the raw public `gastrulation_erythroid` dataset:

```bash
pip install "scvelo==0.3.4" "scanpy==1.10.4" "anndata==0.11.4" "numpy==1.26.4" "scipy==1.13.1" "pandas==2.3.3"
python scripts/run_scvelo_baseline.py
```

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/erythroid-rna-velocity-time-reversal/
- **Lixiviant Workflows:**
  - `expression.kinetics.velocity-audit` (`v2`): https://lixiviant.ai/docs/modules/expression/kinetics-velocity-audit/
- **Upstream Baseline Tools:** `scVelo` v0.3.4 (`https://github.com/theislab/scvelo`, `https://scvelo.readthedocs.io/`), `Scanpy` v1.10.4 (`https://github.com/scverse/scanpy`), `AnnData` v0.11.4 (`https://github.com/scverse/anndata`)
- **Primary Dataset & License:** Pijuan-Sala et al. (2019), `E-MTAB-6967` / `PRJEB28586` / `GSE87038` (`https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6967`, DOI `https://doi.org/10.1038/s41586-019-0933-9`) & Barile et al. (2021), `erythroid_lineage.h5ad` (`https://doi.org/10.6084/m9.figshare.14465562`, DOI `https://doi.org/10.1186/s13059-021-02414-y`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)

## License

- Underlying mouse gastrulation single-cell dataset: **CC BY 4.0** (Pijuan-Sala et al., *Nature* 2019; Barile et al., *Genome Biology* 2021).
- Companion scripts and derived summary tables in this directory: **MIT License**.
