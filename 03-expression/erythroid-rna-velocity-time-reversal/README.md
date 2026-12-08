# Erythroid RNA Velocity Time-Reversal Audit (`expression.kinetics.velocity-audit`)

Companion data tables, standalone verifier, and `scVelo` baseline reproduction script for the Lixiviant analysis [**When RNA velocity runs red-blood-cell maturation backwards in time**](https://lixiviant.ai/analyses/erythroid-rna-velocity-time-reversal/).

## Quick 1-Second Verification (Zero External Dependencies)

```bash
python scripts/verify_erythroid_velocity_audit.py
```

Using only the Python 3 standard library, `verify_erythroid_velocity_audit.py` checks:
1. All **9,815 mouse gastrulation erythroid cells** (`E7.0` to `E8.5`) from Pijuan-Sala et al. (*Nature* 2019; `E-MTAB-6967` / `GSE87038`) and Barile et al. (*Genome Biology* 2021):
   - `scVelo` dynamical `latent_time` correlates **negatively** with physical embryonic harvest day (`Spearman ρ = -0.8105` overall; `-0.8097` across `Erythroid1–3`; `-0.9357` against canonical `Blood progenitors 1 → Erythroid3` order).
   - Restricting to high-confidence cells (`velocity_confidence ≥ 0.85`; `7,716 / 9,815` cells, `78.6%`) leaves the reversal slightly worse (`ρ = -0.8134`).
   - `scVelo` stochastic `velocity_pseudotime` reverses across `Erythroid1–3` (`ρ = -0.7732`).
   - Canonical erythroid MURK genes rise sharply in raw spliced UMI counts from `E7.0` to `E8.5` (`Smim1`: `0.51 → 9.02`, `17.6×`; `Hba-x`: `0.00 → 897.86`) while receiving negative `scVelo` velocities.
2. All **569 audited target genes** (union of `450` dynamical velocity genes, `299` stochastic velocity genes, and `89` Barile et al. MURK genes) evaluated blind to stage and cell type in Lixiviant's [`expression.kinetics.velocity-audit`](https://lixiviant.ai/docs/modules/expression/kinetics-velocity-audit/) across two passes:
   - Pass 1 (finite-sample raw UMI snapshots): `569 / 569` (`100%`) return `INCONCLUSIVE` (`0` false reversals).
   - Pass 2 (zero-noise single-rate moment-cone screen): `28 / 569` return `MODEL_INCONSISTENT` — hitting Barile et al. MURK genes **`3.5×` more often** (`11 / 89` = `12.4%` vs. `17 / 480` = `3.5%`; odds ratio `3.84`, two-sided Fisher's exact `p = 0.00164`).
3. Direct single-rate ODE verification of both the opposite-drift alias (`u = 1 + 0.01 s^2` on `s ∈ [1, 2]`, forward `γ/β = 0.2` vs. reversed `γ/β = 2.0`, both strictly positive transcription `α(t) > 0`) and the positive-cone control (`u = s^4` on `s ∈ [1, 2]`, where any reverse traversal forces `α(1) < -27.0 < 0`, certifying `IDENTIFIED_ORIENTATION`).

## Contents

| Path | Description |
| --- | --- |
| `data/erythroid_569gene_velocity_audit.csv` | Per-gene summary for all 569 audited genes (raw `E7.0`/`E8.5` spliced UMI means, true stage correlation, `scVelo` stochastic/dynamical velocities, MURK status, and Lixiviant audit outcomes). |
| `data/erythroid_9815cell_stage_summary.csv` | Per-cell summary across all 9,815 cells (harvest stage, cell type, UMAP coordinates, `scVelo` pseudotime/latent time/confidence, and raw unspliced/spliced UMI counts for `Smim1`, `Hba-x`, and `Hbb-bh1`). |
| `data/erythroid_stage_progression_summary.csv` | Aggregated progression across all 7 physical embryonic stages (`E7.0` through `E8.5`). |
| `data/velocity_alias_and_rank_witnesses.json` | Sanitized decimal summary of the opposite-drift alias witnesses, positive-cone orientation control, stationary rank-repair result (`ONE_ADDITIONAL_ROW_RESTORES_OPERATOR_RANK`), and `scVelo` baseline metrics. |
| `scripts/verify_erythroid_velocity_audit.py` | Pure Python 3 standard-library verifier (`< 1 s`). |
| `scripts/run_scvelo_baseline.py` | End-to-end `scVelo 0.3.4` baseline reproduction script (requires `scvelo`, `scanpy`, `anndata`). |
| `DATA_PROVENANCE.md` | Dataset licensing, checksums, and literature citations. |

## Reproducing the Full `scVelo` Baseline

To rerun `scVelo` (`stochastic` and `dynamical` modes) from the raw public `gastrulation_erythroid` dataset:

```bash
pip install "scvelo==0.3.4" "scanpy==1.10.4" "anndata==0.11.4" "numpy==1.26.4" "scipy==1.13.1" "pandas==2.3.3"
python scripts/run_scvelo_baseline.py
```

## License

- Underlying mouse gastrulation single-cell dataset: **CC BY 4.0** (Pijuan-Sala et al., *Nature* 2019; Barile et al., *Genome Biology* 2021).
- Companion scripts and derived summary tables in this directory: **MIT License**.
