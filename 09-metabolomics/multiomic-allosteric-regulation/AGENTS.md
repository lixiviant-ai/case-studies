# AGENTS.md: Multi-Omic Contradiction & Allosteric Regulation Companion

This file gives coding agents and research assistants exact verification commands, immutable scientific invariants, and live Lixiviant workflow endpoints for the `multiomic-allosteric-regulation` companion kit.

## Quick Verification Commands

Run offline verification with zero third-party packages (< 1 s):

```bash
python -B verify_yeast_multiomics.py
```

Run full raw-source recomputation from pinned upstream repositories (`numpy`, `pandas`, `scipy`, `rdata`):

```bash
python -B fetch_public_inputs.py
python -B run_simmer_and_pairwise_baseline.py
```

## Immutable Quantitative Invariants

- **38 evaluable Hackett et al. (2016) reactions:** 14 `SIMMER`-flagged irreversible, 6 `SIMMER`-flagged near-equilibrium reversible, 10 unflagged irreversible, and 8 unflagged near-equilibrium reversible.
- **Passive exclusion strata at 95% CI:**
  - C6 corner panel (15 pairs/reaction): 10/14 `SIMMER`-irr, 5/10 unflagged-irr, 0/14 reversible forced, 6/22 irreversible (6/29 total) sole effectors excluded.
  - Full 20-to-25 chemostat panel (10,512 total pairs; 6,342 verified irreversible pairs): 14/14 `SIMMER`-irr, 7/10 unflagged-irr (21/24 irreversible total), 0/14 reversible forced, 7/22 irreversible (7/29 total) sole effectors excluded. Every one of 23 verified irreversible reactions satisfies subset monotonicity (full excluded pairs >= C6 excluded pairs).
  - Floor-truncated 95% CI lower bounds: `Pdc1` >= 12.81x, `Cdc19` >= 6.90x, `Fks1`/`Gsc2` >= 5.84x, `Gdh1`/`Gdh3` >= 5.77x, `Pfk1`/`Pfk2` >= 5.01x, `Vtc1-4` (`r_4040`, `VTC3/VTC4/VTC2`) >= 4.56x, `Aro3`/`Aro4` >= 3.98x, `Idh1`/`Idh2` >= 3.58x, `Arg5,6` >= 2.33x, `Gln1` >= 1.09x (6/276 across 24 in-floor conditions excluding `U0.22`; 6/300 at floor 10,000). `CPA2`/`CPA1` (`r_0250`) is out-of-floor at 1,000 and 0/15 (C6) / 0/190 (full) at floor 10,000.
- **Pairwise effector screen & cooperativity:** Native `effector_pairs` excludes `Cdc19` citrate (inhibitor) plus FBP (activator) jointly at 95% CI (>= 1.80x on `C0.05` to `P0.05`, 64 excluded edges across 25 chemostats; other 4/5 tested pairs compatible). On `Pdc1`, live `hill_n` set to 2 scales denominator support only (10/15, >= 12.81x). Under an analytical positive Hill law $S^n / (K^n + S^n)$, quadratic $n = 2$ still excludes `C0.05` to `C0.30` (>= 1.49x) and `C0.05` to `P0.30` (>= 1.45x), while tetrameric $n \ge 3$ absorbs the 95% CI gap.
- **Cross-modal 3-assay consistency (24 irreversible reactions, 95% CI):** 15/24 contradict jointly with 0.00 fold-change discrepancy against `allosteric_38reactions_audit.csv`; 15/15 pass all three 2-assay pairwise checks within dataset ceilings; 15/15 emit a minimal 4-row Irreducible Inconsistent Subsystem (IIS) whose minimum relaxation equals the unexplained log2 shortfall.
- **Shen et al. (2024) FY4 $D = 0.28\text{ h}^{-1}$ ATP capacity (exact 3.0 ATP per `ATPS_m`):** 74.84 (`C4` Optimistic) > 58.83 (`N4` Adaptive, -21.4%) > 42.85 mmol ATP/gDW/h (Single-Plan Committed, -42.7%); under $^{13}\text{C}$-MFA 95% CI turnover bounds, ceilings are 77.09 > 58.27 > 42.31. All three measured net glycolytic plus oxidative phosphorylation (oxphos) ATP demands (`3*ATPS_m + PGK_c + PYK_c - HEX1_c - PFK_c`, excluding minor `SUCOAS_m`/`FTHFL_c`) lie strictly between Committed and Adaptive (`P4` 44.21, `C4` 44.73, `N4` 47.09). Singleton `C4` control is 74.84 across all three modes; unpinned `N4 CDC19` proteoform handoff is 39.62 > 8.75 (-77.9%) > 0.00.

## Public Lixiviant Workflows & Boundaries

- Never redistribute upstream `.rda` or `.RData` files in this repository (`fetch_public_inputs.py` downloads them on demand).
- All conclusions remain conditional on declared stoichiometry, GPR assembly law, equilibrium floor (2 reversible, 1,000 irreversible), empirical 95% CI boxes, and Shen calibration basis (0.50 g/gDW, 110 Da, 3.0 ATP/`ATPS_m`). Compatibility or abstention never implies unregulated kinetics.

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
- **Primary Datasets & Licenses:** Hackett et al. (*Science* 2016, https://doi.org/10.1126/science.aaf2786, PMC5414049: https://pmc.ncbi.nlm.nih.gov/articles/PMC5414049/); Shen et al. (*Nature Chemical Biology* 2024, https://doi.org/10.1038/s41589-024-01571-y, https://github.com/yihuishen/metabolic_flux_regulation, Apache-2.0: https://www.apache.org/licenses/LICENSE-2.0)
