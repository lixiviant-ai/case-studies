# Multi-Omic Contradiction & Allosteric Regulation Audit (Yeast Proteomics, Metabolomics & Fluxomics)

Companion verification kit for the Lixiviant analysis at https://lixiviant.ai/analyses/multiomic-allosteric-regulation/.

## Quick Verification (< 1 second, Python 3 stdlib only)

```bash
python verify_yeast_multiomics.py
```

`verify_yeast_multiomics.py` requires zero external packages and independently checks all five quantitative findings from `tables/`:

1. **38-reaction Hackett et al. (2016) strata & subset monotonicity:** Verifies 10/14 `SIMMER`-flagged and 5/10 unflagged irreversible passive exclusions on the 6-condition C/N/P panel (C6). Across 10,512 condition pairs on the full 20-to-25 chemostat panel (6,342 verified irreversible pairs), exclusions expand monotonically on all 23 in-floor irreversible reactions to 14/14 `SIMMER`-flagged and 7/10 unflagged irreversible reactions (21/24 total), with 0/14 reversible forced exclusions and 6/22 (C6) to 7/22 (full panel) excluded irreversible sole effectors (6/29 to 7/29 total).
2. **Strict floor-truncated 95% CI bounds & `Cdc19` pairwise effector exclusion:** Verifies `Pdc1` >= 12.81x, `Cdc19` >= 6.90x, `Pfk1`/`Pfk2` >= 5.01x, and unflagged `Idh1`/`Idh2` >= 3.58x. Also checks the joint monotone citrate (inhibitor) plus FBP (activator) exclusion on `Cdc19` (`C0.05` to `P0.05`, >= 1.80x across 64 condition-pair edges on 25 chemostats).
3. **Concrete 6-condition passive reversible fit on `Fum1` (`r_0451`):** Verifies that one passive reversible Michaelis-Menten parameter set (apparent $K_{\text{eq}} = 26.73$ in Hackett whole-cell pool units) sits strictly inside raw empirical 95% CI measurement boxes across all 6 C/N/P chemostats.
4. **Same-culture 3-assay cross-modal contradictions (24 irreversible reactions, 95% CI):** Verifies 15/24 joint contradictions with 0.00 fold drift against `allosteric_38reactions_audit.csv`, 15/15 hidden 3-way contradictions passing every 2-assay check within dataset ceilings, and 15/15 minimal 4-row Irreducible Inconsistent Subsystems (IIS) whose minimum relaxation equals the log2 shortfall. Explicit 2-assay feasible triples are verified on `Pdc1`, `Cdc19`, `Pfk1`/`Pfk2`, and `Idh1`/`Idh2`.
5. **Calibrated ATP capacity staircase (Shen et al. 2024, `FY4` $D = 0.28\text{ h}^{-1}$, exact 3.0 ATP per `ATPS_m`):** Verifies 74.84 (`C4` Optimistic) > 58.83 (`N4` Adaptive, -21.4%) > 42.85 mmol ATP/gDW/h (Single-Plan Committed, -42.7%), plus $^{13}\text{C}$-MFA 95% CI turnover bounds (77.09 > 58.27 > 42.31). Confirms strict bracketing of all three measured net glycolytic plus oxidative phosphorylation (oxphos) ATP demands (44.21, 44.73, 47.09 mmol ATP/gDW/h) between Committed and Adaptive, the zero-gap `C4` singleton control (74.84), the unpinned `N4 CDC19` proteoform handoff (39.62 > 8.75 > 0.00), and all 10 rows in `tables/calibrated_atp_capacity_ladder.csv`.

## Full Raw-Source Baseline Recomputation

To fetch the pinned upstream repositories (`shackett/simmer@7138a45` and `yihuishen/metabolic_flux_regulation@4ca31a15`) and recompute raw FVA checks (38/38), SIMMER-spirit Michaelis-Menten baselines, cross-modal bounds (24/24), and Shen et al. calibrated 3-ATP enzyme ceilings directly from the upstream `.rda` and `.RData` archives:

```bash
python fetch_public_inputs.py
python run_simmer_and_pairwise_baseline.py
```

## Contents

| Path | Description |
| --- | --- |
| `verify_yeast_multiomics.py` | Zero-dependency Python 3 stdlib verifier checking all five quantitative pillars at 95% CI |
| `run_simmer_and_pairwise_baseline.py` | Parses upstream `.rda`/`.RData` files, recomputes baselines, and asserts agreement with `tables/*.csv` |
| `fetch_public_inputs.py` | Downloads pinned upstream repositories (`shackett/simmer@7138a45` and `yihuishen/metabolic_flux_regulation@4ca31a15`) |
| `AGENTS.md` | Agent-facing operating guide, invariants, and live Lixiviant workflow pointers |
| `SKILL.md` | Step-by-step reusable skill for running and adapting this multi-omic audit workflow |
| `DATA_PROVENANCE.md` | Dataset provenance, Crossref-verified citations, unit conversions, and reversibility stratification |
| `citations_verified.json` | 9 Crossref-verified primary citations and DOIs |
| `sha256_manifest.json` | SHA-256 digests for sanitized companion files and pinned upstream raw inputs |
| `tables/allosteric_38reactions_audit.csv` | Complete 38-reaction Hackett et al. (2016) C6 and 20-to-25 chemostat audit, effector screens, and baselines |
| `tables/cross_modal_24irr_hackett_audit.csv` | All 24 evaluable irreversible Hackett reactions comparing 2-assay vs. joint 3-assay consistency and 4-row IIS |
| `tables/calibrated_atp_capacity_ladder.csv` | 10-threshold Shen et al. (2024) 3-ATP capacity staircase across fixed and $^{13}\text{C}$-MFA 95% CI turnovers |
| `tables/showcase_reactions.json` | Quantitative records for focal switches, `Cdc19` pairwise exclusion, `Fum1` reversible fit, 2-assay points, and Shen ATP ceilings |
| `figures/render.py` | Deterministic `lixfig` dark-plate renderer reading strictly from `tables/` |
| `figures/lixfig.py` | Self-contained Lixiviant figure style and audit module |
| `figures/multiomic-allosteric-hero.png` | Figure 1 (1600x900): 38-reaction allosteric audit and `Cdc19` pairwise exclusion (`.svg` and `.json` manifest beside it) |
| `figures/proteomics-to-metabolomics-handoff.png` | Figure 2 (1600x1600): Same-culture 3-assay conflicts and calibrated 3-ATP capacity staircase (`.svg` and `.json` manifest beside it) |
| `figures/README.md` | Panel-to-table provenance map and rendering instructions |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/multiomic-allosteric-regulation/
- **Lixiviant Workflows:**
  - `metabocert.allosteric-discovery.v1`: https://lixiviant.ai/docs/modules/metabolomics/allosteric-discovery/
  - `cross-modal.observation-consistency.v1`: https://lixiviant.ai/docs/modules/metabolomics/observation-consistency/
  - `metabocert.calibrated-pool-service.v1`: https://lixiviant.ai/docs/modules/metabolomics/calibrated-pool-service/
  - `proteomics.capacity-decisions.v1`: https://lixiviant.ai/docs/modules/proteomics/capacity-decisions/
- **Workflow Catalog & MCP:** https://lixiviant.ai/workflows · https://lixiviant.ai/mcp
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/09-metabolomics/multiomic-allosteric-regulation
- **Upstream Baseline Tools:** `simmer@7138a45` (https://github.com/shackett/simmer), `equilibrator-api` 0.9.0 (https://pypi.org/project/equilibrator-api/), `cobra` 0.32.1 (https://pypi.org/project/cobra/), `pytfa` 0.9.4 (https://pypi.org/project/pytfa/), `scipy` 1.18.1 (https://pypi.org/project/scipy/), `statsmodels` 0.15.0 (https://pypi.org/project/statsmodels/), `rdata` 1.1.0 (https://pypi.org/project/rdata/)
- **Primary Datasets & Licenses:**
  - Hackett et al. (*Science* 2016), DOI https://doi.org/10.1126/science.aaf2786 (PMC5414049: https://pmc.ncbi.nlm.nih.gov/articles/PMC5414049/; `shackett/simmer@7138a45`, fetch-only, no OSI license)
  - Shen et al. (*Nature Chemical Biology* 2024), DOI https://doi.org/10.1038/s41589-024-01571-y (https://github.com/yihuishen/metabolic_flux_regulation, commit `4ca31a15`, Apache-2.0: https://www.apache.org/licenses/LICENSE-2.0)
  - Link, Kochanowski & Sauer (*Nature Biotechnology* 2013), DOI https://doi.org/10.1038/nbt.2489
