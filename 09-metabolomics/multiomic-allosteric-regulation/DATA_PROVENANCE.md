# Data Provenance — Multi-Omic Contradiction & Allosteric Regulation Audit

This companion kit redistributes **zero** third-party `.Rda`, `.RData`, or publisher `.xlsx` files. All primary inputs are open public yeast multi-omics datasets fetched from their original repositories via `fetch_public_inputs.py`.

## Primary Public Datasets

1. **Hackett et al. (*Science* 2016)** — *Systems-level analysis of mechanisms regulating yeast metabolic flux*
   - Publication: *Science* 354(6311), aaf2786 (2016); DOI: `10.1126/science.aaf2786`; PMCID: `PMC5414049`
   - Code & Processed Data Repository: `https://github.com/shackett/simmer` (pinned commit `7138a45`)
   - Primary File Used: `data/reactionForms.rda` (56 unique *Saccharomyces cerevisiae* reactions / 93 kinetic mechanisms across 25 steady-state chemostats spanning five nutrient limitations — phosphate `P`, carbon `C`, nitrogen `N`, leucine `L`, uracil `U` — at five dilution rates `0.05–0.30 h⁻¹`)
   - Measurement Scales Verified Directly from `R/MCMC_NNLS_functions.R`:
     - `rxnMet` and `met_SD`: base-2 log intracellular metabolite abundances and replicate standard deviations
     - `enzymeAbund` and `enzymePrec`: base-2 log relative enzyme abundances and replicate precisions (`SE = 1 / sqrt(enzymePrec)`)
     - `flux`: quadratic-programming FBA (`standardQP`) and flux variability bounds (`FVAmin`, `FVAmax`). All 38 evaluable reactions have strictly positive raw oriented `FVAmin`, `FVAmax`, and `standardQP` across all six cross-nutrient conditions (`C0.05`, `C0.30`, `N0.05`, `N0.30`, `P0.05`, `P0.30`). Each condition's flux interval uses the conservative hull `[min(FVAmin, FVAmax, standardQP), max(FVAmin, FVAmax, standardQP)]`—strictly enclosing `standardQP` and handling rare upstream inverted `FVAmin > FVAmax` cells (notably `r_0959` `N0.30`) without dropping `standardQP`—with a conservative `±5%` minimum width buffer applied only when the positive hull collapses to a single point (`hi - lo < 1e-4 * standardQP`).
   - Biochemical Benchmark Anchor: In `PMC5414049`, Hackett et al. tested 10 of SIMMER's strongest novel predictions *in vitro* and confirmed 3 (`Arg3` inhibition by L-alanine, `Pdc1` inhibition by phenylpyruvate, `Cdc19` inhibition by citrate), while explicitly noting `Aro3`/`Aro4` (DAHP synthase) inhibition by phenylpyruvate as a correlated-metabolite false positive.

2. **Shen et al. (*Nature Chemical Biology* 2024)** — *Mitochondrial ATP generation is more proteome efficient than glycolysis*
   - Publication: *Nature Chemical Biology* 20(9), 1123–1132 (2024); DOI: `10.1038/s41589-024-01571-y`
   - Repository: `https://github.com/yihuishen/metabolic_flux_regulation` (`Apache-2.0` license)
   - Primary Files Used:
     - `Sace_Isor_flux_regulation/flux_enzyme_correlation_20220128.RData` (`group.SC`, `flux.SC`, `condition.SC`)
     - `Sace_Isor_flux_regulation/flux_enzyme_correlation/turnover_number.RData` (`turnover`)
   - Calibrated Enzyme Inventory Conversion (verified directly from `flux_enzyme_correlation_yeast.R`):
     - Total yeast protein mass fraction: `0.50 g protein / gDW` (`50%` of dry cell weight)
     - Mean amino-acid residue molecular weight: `110 Da` (`MW = 110 * Length` g/mol)
     - Calibrated subunit concentration: `Inventory (nmol/gDW) = (0.50 * f / (110 * Length)) * 1e9`
     - Oligomeric complex stoichiometry: monomeric active-site basis for `CDC19` (`PYK_c`), `PGK1` (`PGK_c`), and `PDC1` (`PYRDC_c`); `α3β3` complex basis (`ATP1 / 3`) for mitochondrial F1F0 ATP synthase (`ATPS_m`); `α4β4` hetero-octamer basis (`PFK1 / 4`) for `PFK_c`.
     - Flux unit conversion: `1 mmol/gDW/h = 10,000 / 36 ≈ 277.78 nmol/gDW/s`.

## Reversibility Stratification

In Hackett et al.'s `reactionForms.rda`, the `Reversible` flag records unidirectional flux sign rather than proximity to thermodynamic equilibrium. For rigorous passive-kinetics auditing, we stratify the 38 evaluable reactions by standard biochemical thermodynamics:
- **Reversible near-equilibrium reactions (14 evaluable: 6 SIMMER-flagged + 8 unflagged controls):** `ADK1` (`r_0148`), `ARG4` (`r_0207`), `AAT2` (`r_0216`), `ACO1` (`r_0302`), `FBA1` (`r_0450`), `FUM1` (`r_0451`), `TDH1/2/3` (`r_0486`), `GPD1/2` (`r_0491`), `BAT2` isoleucine and leucine transaminases (`r_0663`, `r_0699`), `PGK1` (`r_0892`), `GPM1` (`r_0893`), `TPI1` (`r_1054`), and `UGP1` (`r_1084`). These include reversible product binding and conservative thermodynamic driving bounds (`K_eq / Q >= 2`).
- **Irreversible reactions (24 evaluable: 14 SIMMER-flagged + 10 unflagged controls):** Forward substrate kinetics far from equilibrium (`K_eq / Q >= 1000`), including `CDC19` (`r_0962`), `PFK1/2` (`r_0886`), `PDC1` (`r_0959`), `ARG3` (`r_0816`), `ARO3/4` (`r_0042`), `IDH1/2` (`r_0658`), `GLN1` (`r_0476`), `PRO1` (`r_0468`), `HOM3` (`r_0215`), `GDH1/3` (`r_0471`), `TPS2` (`r_1051`), and `LYS20/21` (`r_1838`).
