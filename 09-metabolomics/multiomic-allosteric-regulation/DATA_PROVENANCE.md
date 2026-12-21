# Data Provenance: Multi-Omic Contradiction & Allosteric Regulation Audit

This companion kit redistributes zero third-party `.rda`, `.RData`, or publisher `.xlsx` files. All primary inputs are open public *Saccharomyces cerevisiae* multi-omics datasets fetched from their original pinned repositories via `fetch_public_inputs.py`. Full SHA-256 digests for all upstream raw files and sanitized outputs are recorded in `sha256_manifest.json`, and all 9 Crossref-verified primary references are recorded in `citations_verified.json`.

## Primary Public Datasets

1. **Hackett et al. (*Science* 2016): *Systems-level analysis of mechanisms regulating yeast metabolic flux***
   - Publication: Hackett, S. R., Zanotelli, V. R. T., Xu, W., Goya, J., Park, J. O., Perlman, D. H., Gibney, P. A., Botstein, D., Storey, J. D., & Rabinowitz, J. D. (2016), *Science* 354(6311), aaf2786; DOI: https://doi.org/10.1126/science.aaf2786; open-access text: https://pmc.ncbi.nlm.nih.gov/articles/PMC5414049/
   - Code & Processed Data Repository: https://github.com/shackett/simmer (pinned commit `7138a45fb9653ce50d8556676a9fd1cc00bf0395`; no OSI license file, fetch-only)
   - Primary File Used: `data/reactionForms.rda` (56 unique yeast reactions / 93 kinetic mechanisms across 25 steady-state chemostats spanning five nutrient limitations: phosphate `P`, carbon `C`, nitrogen `N`, leucine `L`, uracil `U`, across five dilution rates $0.05$ to $0.30\text{ h}^{-1}$)
   - Measurement Scales Verified from `R/MCMC_NNLS_functions.R`:
     - `rxnMet` and `met_SD`: base-2 log intracellular metabolite abundances and replicate standard deviations.
     - `enzymeAbund` and `enzymePrec`: base-2 log relative enzyme abundances and replicate precisions (`SE = 1 / sqrt(enzymePrec)`).
     - `flux`: quadratic-programming FBA (`standardQP`) and flux variability bounds (`FVAmin`, `FVAmax`). All 38 evaluable reactions have strictly positive raw oriented `FVAmin`, `FVAmax`, and `standardQP` across the six C/N/P corner conditions (`C0.05`, `C0.30`, `N0.05`, `N0.30`, `P0.05`, `P0.30`). Each condition uses the conservative hull enclosing `FVAmin`, `FVAmax`, and `standardQP`, applying a 5% minimum half-width only when positive bounds collapse to a point (`hi - lo < 1e-4 * standardQP`). Extending the same positive-bound filter across all five nutrient limitations yields 20 to 25 conditions per reaction (10,512 pairs total; 6,342 verified irreversible pairs).
   - Biochemical Benchmark Anchor: In PMC5414049, Hackett et al. assayed 10 of `SIMMER`'s strongest novel candidates *in vitro* and confirmed 3 (`Arg3` inhibition by L-alanine, `Pdc1` inhibition by phenylpyruvate, `Cdc19` inhibition by citrate), while documenting `Aro3`/`Aro4` inhibition by phenylpyruvate as a correlated-metabolite false positive.

2. **Shen et al. (*Nature Chemical Biology* 2024): *Mitochondrial ATP generation is more proteome efficient than glycolysis***
   - Publication: Shen, Y., Dinh, H. V., Cruz, E. R., Chen, Z., Bartman, C. R., Xiao, T., Call, C. M., Ryseck, R.-P., Pratas, J., Weilandt, D., Baron, H., Subramanian, A., Fatma, Z., Wu, Z.-Y., Dwaraknath, S., Hendry, J. I., Tran, V. G., Yang, L., Yoshikuni, Y., Zhao, H., Maranas, C. D., Wühr, M., & Rabinowitz, J. D. (2024), *Nature Chemical Biology* 20(9), 1123-1132 (23 authors); DOI: https://doi.org/10.1038/s41589-024-01571-y
   - Repository: https://github.com/yihuishen/metabolic_flux_regulation (pinned commit `4ca31a159669a42bbd4bca90b3388d3950997312`; Apache-2.0 license: https://www.apache.org/licenses/LICENSE-2.0)
   - Primary Files Used:
     - `Sace_Isor_flux_regulation/flux_enzyme_correlation_20220128.RData` (`group.SC`, `flux.SC`, `condition.SC`)
     - `Sace_Isor_flux_regulation/turnover_number.RData` (`turnover`)
   - Calibrated Enzyme Inventory & Exact ATP Stoichiometry (verified from `flux_enzyme_correlation_yeast.R`):
     - Total yeast protein mass fraction: 0.50 g protein/gDW; mean amino-acid residue molecular weight: 110 Da (`MW = 110 * Length` g/mol).
     - Calibrated subunit concentration: `Inventory (nmol/gDW) = (0.50 * f / (110 * Length)) * 1e9`.
     - Oligomeric active-site basis: monomeric `CDC19` (`YAL038W`, 1.0 net cytosolic ATP per `PYK_c` turnover because `HEX1_c` and `PFK_c` consume the `PGK_c` ATP equivalent); $\alpha_3\beta_3$ complex `ATPS_m` (`ATP1`/3 from `YBL099W`, exact 3.0 ATP per `ATPS_m` reaction turnover).
     - Net glycolytic plus oxidative phosphorylation (oxphos) ATP demand definition: `3*ATPS_m + PGK_c + PYK_c - HEX1_c - PFK_c` (excluding minor `SUCOAS_m` and `FTHFL_c` fluxes), yielding 44.73 (`C4`), 44.21 (`P4`), and 47.09 (`N4`) mmol ATP/gDW/h.
     - Flux unit conversion: 1 mmol/gDW/h = 277.78 nmol/gDW/s (10,000 / 36).

## Reversibility Stratification & Scope Caveats

In `reactionForms.rda`, the upstream `Reversible` flag records unidirectional flux sign rather than proximity to equilibrium. We stratify the 38 evaluable reactions by standard biochemical thermodynamics:

- **Reversible near-equilibrium reactions (14 evaluable: 6 `SIMMER`-flagged + 8 unflagged controls):** `ADK1` (`r_0148`), `ARG4` (`r_0207`), `AAT2` (`r_0216`), `ACO1` (`r_0302`), `FBA1` (`r_0450`), `FUM1` (`r_0451`), `TDH1/2/3` (`r_0486`), `GPD1/2` (`r_0491`), `BAT2` isoleucine and leucine transaminases (`r_0663`, `r_0699`), `PGK1` (`r_0892`), `GPM1` (`r_0893`), `TPI1` (`r_1054`), and `UGP1` (`r_1084`). These retain reversible product binding with equilibrium floor $K_{\text{eq}}/Q \ge 2$. On `Fum1` (`r_0451`), the passive fit uses apparent $K_{\text{eq}} = 26.73$ in Hackett et al.'s whole-cell relative metabolite units (observed malate/fumarate reaches ~22.6 in `N0.05` vs. dilute cytosolic $K_{\text{eq}}' \approx 4.4$).
- **Irreversible reactions (24 evaluable: 14 `SIMMER`-flagged + 10 unflagged controls):** Forward substrate kinetics with equilibrium floor $K_{\text{eq}}/Q \ge 1000$, including `CDC19` (`r_0962`), `PFK1/2` (`r_0886`, limiting-subunit heteromer law), `PDC1` (`r_0959`), `ARG3` (`r_0816`), `ARO3/4` (`r_0042`), `IDH1/2` (`r_0658`), `GLN1` (`r_0476`, 24 in-floor conditions excluding `U0.22` and 6/300 at floor 10,000), `CPA2/CPA1/YJL130C` (`r_0250`, out-of-floor at 1,000 and 0/15 & 0/190 at floor 10,000), `PRO1` (`r_0468`), `HOM3` (`r_0215`), `GDH1/3` (`r_0471`), `TPS2` (`r_1051`), `LYS20/21` (`r_1838`), and `VTC3/VTC4/VTC2` (`r_4040`).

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
- **Primary Datasets & Citations:**
  - Hackett et al. (*Science* 2016): https://doi.org/10.1126/science.aaf2786 (PMC5414049: https://pmc.ncbi.nlm.nih.gov/articles/PMC5414049/)
  - Shen et al. (*Nature Chemical Biology* 2024): https://doi.org/10.1038/s41589-024-01571-y (Apache-2.0: https://www.apache.org/licenses/LICENSE-2.0)
  - Link, Kochanowski & Sauer (*Nature Biotechnology* 2013): https://doi.org/10.1038/nbt.2489
  - Chubukov et al. (*Molecular Systems Biology* 2013): https://doi.org/10.1038/msb.2013.66
  - Boer et al. (*Molecular Biology of the Cell* 2010): https://doi.org/10.1091/mbc.e09-07-0597
  - Noor et al. (*PLoS Computational Biology* 2014): https://doi.org/10.1371/journal.pcbi.1003483
  - Beber et al. (*Nucleic Acids Research* 2022): https://doi.org/10.1093/nar/gkab1106
  - Ebrahim et al. (*BMC Systems Biology* 2013): https://doi.org/10.1186/1752-0509-7-74
  - Salvy et al. (*Bioinformatics* 2019): https://doi.org/10.1093/bioinformatics/bty499
