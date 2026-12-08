# Enhancer-to-Gene Pathway Mirages (K562 ENCODE-rE2G)

Companion data, reproducible baseline scripts, and standalone witness verifier for the Lixiviant analysis:
**[Linking enhancers to a single gene invents false pathways—tested against 10,356 K562 CRISPRi perturbations](https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/)**

## Quick Verification (< 1 second, Python standard library only)

```bash
python verify_e2g_witness.py
python run_e2g_pathway_baseline.py
```

* `verify_e2g_witness.py` verifies that every attaining pass/fail witness edge in `inputs/witness_*_links.tsv` belongs to the pre-perturbation candidate table (`inputs/links.tsv`), obeys every enhancer's capacity and high-ABC anchor rule, and reproduces the exact central hypergeometric p-values via `math.comb` confirming that both *Signaling by NTRKs* (R-HSA-166520) and *Factors involved in megakaryocyte development and platelet production* (R-HSA-983231) span from p < 10⁻¹⁰ to p > 0.70 across valid pre-perturbation assignments.
* `run_e2g_pathway_baseline.py` reproduces the 12-pathway Reactome Release 98 baseline, enhancer skipping and pleiotropy counts across all 214 active distal K562 enhancers, the size-matched active-enhancer control (removing the 95 non-regulatory bystanders), and cross-checks every count and p-value against `results_sanitized/pathway_e2g_comparison_summary.csv`.

## Repository Contents

* `inputs/links.tsv` — Pre-perturbation enhancer-to-gene candidate link table for the 923-enhancer distal K562 background pool (≥ 5 kb from nearest tested TSS, ≥ 2 benchmarked genes, max ABC ≥ 0.003; union of Nearest-TSS, Top-1 ABC, and ABC ≥ 0.015; zero CRISPRi data).
* `inputs/query_enhancers.tsv` — Pre-perturbation metadata and capacity rules for the 214 active distal K562 query enhancers (max ABC ≥ 0.03).
* `inputs/universe.tsv` — All 2,113 expressed human genes in the K562 benchmark universe.
* `inputs/reactome_audit_family.gmt` — 12-pathway Reactome Release 98 diagnostic audit panel.
* `inputs/witness_ntrk_{pass,fail}_links.tsv` — Attaining pass and fail witness link tables for *Signaling by NTRKs* (R-HSA-166520).
* `inputs/witness_megakaryocyte_{pass,fail}_links.tsv` — Attaining pass and fail witness link tables for *Factors involved in megakaryocyte development and platelet production* (R-HSA-983231).
* `results_sanitized/pathway_e2g_comparison_summary.csv` — Full comparison across Nearest-TSS, Top-1 ABC, K562 CRISPRi truth, active-only controls, element-subset permutation BY q-values, and pre-/post-resolution audit p-value ranges.
* `results_sanitized/enhancer_skipping_ledger.csv` — Enhancer-level ledger across all 214 active distal query enhancers with pre-perturbation candidates and unblinded CRISPRi targets and effect sizes.
* `results_sanitized/minimal_curation_resolution.csv` — The 58 pre-perturbation targeted enhancers touching the 9 fragile pathways and their unblinded CRISPRi resolution outcomes.
* `figures/e2g-pathway-audit-hero.png` & `figures/e2g-enhancer-skipping-locus.png` — Publication figures rendered at 1600×900.
* `DATA_PROVENANCE.md` — Exact accessions, DOIs, and licenses for all public source datasets.

## Lixiviant Documentation

* [Quickstart](https://lixiviant.ai/docs/quickstart/)
* [Epigenomics Module](https://lixiviant.ai/docs/modules/epigenomics/)
* [E2G Robustness Audit (`epigenomics.e2g.robustness-audit.v1`)](https://lixiviant.ai/docs/modules/epigenomics/e2g-robustness-audit/)
