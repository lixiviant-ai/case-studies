---
name: multiomic-allosteric-regulation-audit
description: >-
  Audit multi-omic proteomics, LC-MS metabolomics, and fluxomics datasets for
  forced non-passive allosteric regulation, pairwise effector exclusions,
  hidden 3-assay contradictions, and calibrated enzyme-to-ATP capacity gaps
  using Lixiviant live Metabolomics and Proteomics workflows.
---

# Multi-Omic Allosteric Regulation & Calibrated Capacity Audit Skill

Use this workflow when a multi-omic dataset measures matched enzyme abundance, intracellular metabolite pools, and metabolic fluxes across three or more steady-state conditions and you need to separate forced allosteric switches from thermodynamic reversibility, detect hidden 3-assay conflicts, or bound downstream ATP production capacity.

## Step 1: Verify the Reference Yeast Benchmark Offline

Run the zero-dependency verifier to confirm local reproducibility (< 1 s):

```bash
python -B verify_yeast_multiomics.py
```

To rebuild all baseline tables directly from pinned upstream repositories (`shackett/simmer@7138a45` and `yihuishen/metabolic_flux_regulation@4ca31a15`):

```bash
python -B fetch_public_inputs.py
python -B run_simmer_and_pairwise_baseline.py
```

## Step 2: Stratify Thermodynamics & Run Allosteric Discovery

1. Stratify reactions by standard biochemical thermodynamics before calling passive exclusions: retain reversible product binding with equilibrium floor $K_{\text{eq}}/Q \ge 2$ for near-equilibrium steps (`Fum1`, `Fba1`, `Gpm1`, `Aco1`, `Pgk1`, `Tpi1`) and forward irreversible kinetics ($K_{\text{eq}}/Q \ge 1000$) for far-from-equilibrium steps (`Pdc1`, `Cdc19`, `Pfk1`/`Pfk2`, `Idh1`/`Idh2`).
2. Declare multimeric GPR assembly rules explicitly (e.g., limiting-subunit assembly for obligatory heteromers such as `Pfk1`/`Pfk2`).
3. Submit multi-condition empirical 95% CI boxes (single reaction or shared-ESI multi-reaction batch) plus optional candidate `effectors` and `effector_pairs` to `metabocert.allosteric-discovery.v1` (docs: https://lixiviant.ai/docs/modules/metabolomics/allosteric-discovery/).
4. Inspect passive exclusions, sole-effector exclusions, and joint pairwise effector exclusions (such as `Cdc19` citrate inhibitor + FBP activator, excluded at >= 1.80x across 64 pair edges). When interpreting cooperative oligomers like tetrameric `Pdc1`, check whether Hill cooperativity at $n \ge 3$ absorbs the passive gap.

## Step 3: Audit Same-Culture 3-Assay Consistency

1. Project each irreversible reaction's 95% CI shifts onto additive log2 coordinates $(\Delta e, \Delta m, \Delta v)$ constrained by $\Delta v \le \Delta e + \Delta m$ inside empirical dataset ceilings.
2. Submit all three two-assay pairs and the joint 3-assay system to `cross-modal.observation-consistency.v1` (docs: https://lixiviant.ai/docs/modules/metabolomics/observation-consistency/).
3. Flag reactions that pass all three pairwise checks while contradicting jointly, and record the minimal 4-row Irreducible Inconsistent Subsystem (IIS) and exact minimum single-row relaxation margin.

## Step 4: Carry Calibrated Proteomics into ATP Capacity Decisions

1. Convert calibrated proteome mass fractions using declared dry-weight and residue-mass parameters (e.g., 0.50 g protein/gDW, 110 Da mean residue weight, monomeric `CDC19`, $\alpha_3\beta_3$ complex `ATPS_m` = `ATP1`/3) and exact reaction ATP stoichiometry (3.0 ATP per `ATPS_m`, 1.0 net cytosolic ATP per `PYK_c`).
2. Where bottom-up proteomics leaves active vs. basal proteoform fractions unpinned (such as `N4 CDC19`), bound active catalytic capacity first in `proteomics.capacity-decisions.v1` (docs: https://lixiviant.ai/docs/modules/proteomics/capacity-decisions/).
3. Hand calibrated inventories and $^{13}\text{C}$-MFA turnover intervals `[kcat_lo, kcat_hi]` into `metabocert.calibrated-pool-service.v1` (docs: https://lixiviant.ai/docs/modules/metabolomics/calibrated-pool-service/) to separate Optimistic, Adaptive, and Single-Plan Committed ceilings against measured net ATP demand (`3*ATPS_m + PGK_c + PYK_c - HEX1_c - PFK_c`, noting excluded minor steps).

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
