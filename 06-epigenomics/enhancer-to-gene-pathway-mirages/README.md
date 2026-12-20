# Enhancer-to-Gene Pathway Mirages (K562 ENCODE-rE2G)

Companion sanitized tables, reproducible baseline scripts, dark-plate figures, and standalone audit verifier for the Lixiviant analysis:
**[Fixed Enhancer-to-Gene Maps Invent False Pathways: Tested Against 10,356 K562 CRISPRi Perturbations](https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/)**

## Quick Verification (~2 seconds, Python standard library only)

```bash
python verify_e2g_audit.py
python run_e2g_pathway_baseline.py
```

* `verify_e2g_audit.py` uses only the Python standard library (`math.comb`), verifies that every boundary assignment in `inputs/boundary_{ntrk,megakaryocyte,signal_transduction}_{pass,fail}_links.tsv` belongs to the pre-perturbation candidate table (`inputs/links.tsv`) and obeys every enhancer's capacity and high-ABC anchor rule, recomputes full 655-pathway Reactome Release 99 and 650-pathway Release 98 BH-adjusted ORA across Nearest-TSS, Top-1 ABC, default multi-target `ABC >= 0.02`, active-only bystander controls, and CRISPRi ground truth, and checks the five-gene β-globin LCR HS2 pleiotropy and `HBB`-excluded sensitivity result.
* `run_e2g_pathway_baseline.py` reproduces enhancer skipping, pleiotropy, and bystander counts across all 214 active distal K562 enhancers (`119` active, `95` bystanders, `26` pleiotropic; `141/152 = 92.8%` candidate recall) and prints the 13-pathway Reactome Release 99 diagnostic table.

## Headline Findings (Reactome Release 99, 655 Pathways, 5% BH FDR)

* **Nearest-TSS** (`ChIPseeker` 1.50.0, `Signac` 1.17.1, `HOMER` 5.1; 175 genes): `6/8` false positives (`75.0%` in both R99 and R98) and misses *Megakaryocyte/Platelet* (`q = 0.2395` vs. CRISPRi `0.0209`).
* **Top-1 ABC** (175 genes): `2/3` false positives (`66.7%`; `5/6 = 83.3%` in R98) and misses both *Hemostasis* (`0.0836` vs. `0.0104`) and *Megakaryocyte/Platelet* (`0.5005`).
* **Default multi-target `ABC >= 0.02`** (v1.1.2; 236 genes): rescues all `3/3` true pathways yet retains `3/6` false positives (`50.0%`; `4/7 = 57.1%` in R98) from `95` non-regulatory bystanders (`44.4%`). Removing those `95` bystanders yields exact `3/3` true and `0/3` false positives for Active `ABC >= 0.02`, while Active Nearest-TSS still misses *Megakaryocyte/Platelet* (`0.2702`).
* **Live full-catalogue audit (`epigenomics.e2g.robustness-audit.v1`):** `0/655` premature calls before CRISPRi under `nominal_envelopes` (*Signal Transduction* spans `3.28e-32` to `1.000`), `589/655` strictly null (`0/655` enriched) under `score_budgeted` at 10% ABC score loss, `0/13` false calls under 5,000-draw `robust_permutation` on the untruncated `2,037`-enhancer pool (versus `6/8` Nearest-TSS and `5/7` Top-1 ABC permutation FP), clean unsplit positive/negative controls, and exact `3/3` lock on the 12-pathway diagnostic panel at `K = 58` (`worst BH q <= 0.0493`, all FP `>= 0.1074`; R99 `K = 57` locks `2/3` with *Hemostasis* `q = 0.0533`; `0/655` pass full-catalogue worst BH with 156 enhancers unresolved).

## Repository Contents

* `inputs/links.tsv` — Pre-perturbation scored enhancer-to-gene candidate links for all `2,037` distal K562 enhancers (`>= 5 kb` from nearest tested TSS, `>= 2` tested genes; zero CRISPRi outcomes).
* `inputs/query_enhancers.tsv` — Pre-perturbation rules for the `214` active distal query enhancers (`max ABC >= 0.03`).
* `inputs/universe.tsv` — All `2,113` expressed genes in the K562 benchmark universe.
* `inputs/reactome_r99_655.gmt`, `inputs/reactome_r98_650.gmt`, `inputs/reactome_audit_panel_13.gmt` — Full Reactome Release 99 (655), Release 98 (650), and 13-pathway diagnostic panel GMTs.
* `inputs/boundary_{ntrk,megakaryocyte,signal_transduction}_{pass,fail}_links.tsv` — Concrete valid pass/fail boundary link tables verified by `verify_e2g_audit.py`.
* `results_sanitized/pathway_e2g_comparison_summary.csv` — Master comparison table across ORA baselines, bystander controls, 2,037-pool permutation BY `q`, pre-/post-`K=57`/`K=58` nominal ranges, `score_budgeted` status, and unsplit positive controls.
* `results_sanitized/baseline_r98_r99_comparison.csv` — Side-by-side Reactome R98 (650) vs. R99 (655) baseline ORA and active-only bystander controls.
* `results_sanitized/full_catalogue_r99_655_audit.csv` — Full 655-pathway Reactome Release 99 audit table (`nominal_envelopes` + `score_budgeted`).
* `results_sanitized/controls_and_modes_summary.csv` — Summary across all audit modes, unsplit positive controls, and random-214 / housekeeping negative controls.
* `results_sanitized/enhancer_skipping_ledger.csv` — Enhancer-level decomposition across all `214` active distal query enhancers.
* `results_sanitized/minimal_curation_resolution.csv` — The `58` pathway-touching enhancers (`57` in R99 plus `chr8:123157062-123158208`) and their CRISPRi resolution outcomes.
* `figures/` — Self-contained `lixfig.py`, `render_figures.py`, `e2g-pathway-audit-hero.{png,svg,json}` (`1600×900`), and `e2g-enhancer-skipping-locus.{png,svg,json}` (`1600×1600`).
* `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md` — Agent operating rules, reusable audit checklist, and full SHA-256 dataset provenance.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/
- **Lixiviant Workflows:**
  - `epigenomics.e2g.robustness-audit.v1`: https://lixiviant.ai/docs/modules/epigenomics/e2g-robustness-audit/
- **Upstream Baseline Tools:** `ChIPseeker` v1.50.0 (`https://bioconductor.org/packages/release/bioc/html/ChIPseeker.html`), `Signac` v1.17.1 (`https://cran.r-project.org/package=Signac`), `HOMER` v5.1 (`http://homer.ucsd.edu/homer/`), `ABC-Enhancer-Gene-Prediction` v1.1.2 (`https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction`)
- **Primary Dataset & License:** Gschwind et al. (*Nature* 657, 179–190, 2026), `ENCSR998YDI` (`https://www.encodeproject.org/annotations/ENCSR998YDI/`, `EngreitzLab/CRISPR_comparison` v1.0.0 `https://github.com/EngreitzLab/CRISPR_comparison`, DOI `https://doi.org/10.1038/s41586-026-10781-4`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / MIT `https://opensource.org/license/mit`); `cthe4801/e2gscore` v0.1.0 (`https://github.com/cthe4801/e2gscore`, MIT); Reactome Release 99 & 98 (`https://reactome.org/download-data`, CC0 1.0 `https://creativecommons.org/publicdomain/zero/1.0/`)
