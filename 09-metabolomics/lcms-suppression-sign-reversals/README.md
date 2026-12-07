# LC-MS Ion-Suppression Sign Reversals and Thermodynamic Bounds

Public companion archive for [Peak area rose while concentration fell—settled by chromatographic shift](https://lixiviant.ai/analyses/lcms-suppression-sign-reversals/).

## What is in this folder

* `inputs/msv000083353_nist_tomato_c18.tsv` — MS1 EIC peak areas (`±20 ppm`, `±0.18 min` trapezoidal AUC), TIC, PQN, and `0.5 µM` amitriptyline internal-standard values (both all-three-replicate and clean-replicate `r2,r3` means) for 16 MS2-verified features—including the chemically distinct Window 5 anchor `DG(18:2/18:3)` `[M+H]+` (`m/z 615.498`, `RT 14.14 min`)—across the five `NIST SRM 1950` + `Tomato` binary mixture levels (`100/0`, `75/25`, `50/50`, `25/75`, `0/100`; `n = 3` replicates per level) on the `C18` column of MassIVE `MSV000083353` (`CC0 1.0`).
* `inputs/msv000083353_c18rtshift_check.tsv` — Held-out same-vial validation peak areas and shifted apex retention times on `C18RTshift` and `C18polar`.
* `inputs/lcms_suppression_panel.json`, `inputs/lcms_suppression_params.json`, and `inputs/lcms_suppression_params_clean_r2r3.json` — Documented public request files for [`metabocert.workflow.lcms_to_thermodynamics`](https://lixiviant.ai/docs/modules/metabolomics/lcms-to-thermodynamics/) (`mode: "suppression_audit"`), covering both all-three-replicate and clean-replicate (`r2,r3`) audits.
* `inputs/central_carbon_model.json` and `inputs/central_carbon_params.json` — Documented public request files for `metabocert.workflow.lcms_to_thermodynamics` (`mode: "thermodynamics"`) on the canonical Noor et al. (2014) 10-step *E. coli* EMP glycolysis model (`pH 7.5`, `I = 0.25 M`, `T = 298.15 K`, thermal energy `1` *$RT$* `= 2.479 kJ/mol`).
* `suppression_audit_summary.csv` — Side-by-side comparison across all 23 `C18` transitions (Raw AUC, TIC, PQN, and amitriptyline IS on both all-3 and clean-`r2,r3` replicates; Lixiviant `C18`-only concentration `log₂FC` intervals; held-out `C18RTshift` and `C18polar`; and volumetric ground truth).
* `thermodynamic_mdf_summary.csv` — Reaction-by-reaction driving-force comparison (`−ΔG′/`*$RT$* and `kJ/mol`) across all 10 EMP glycolysis steps for naive MS1 plug-in vs. Lixiviant (full four-tier MDF summary: naive `−2.259` *$RT$*, checked raw-domain point `+0.791` *$RT$*, window-robust `+1.849` *$RT$*, optimistic outer-box `+1.909` *$RT$*, pooled bound `+1.916` *$RT$*).
* `run_msv000083353_baseline.py` — Zero-dependency Python 3 script reproducing the `C18` triple-baseline (all-3 and clean `r2,r3`) and held-out chromatographic tables directly from `inputs/*.tsv`.
* `verify_esi_reversal.py` — 36-line zero-dependency Python 3 verifier confirming all core numerical assertions in under 1 second.
* `figures/` — Publication dark-plate figures (`lcms-suppression-sign-reversals-hero.png` and `lcms-suppression-sign-reversals-thermodynamics.png`).

## Quick verification

```bash
python run_msv000083353_baseline.py
python verify_esi_reversal.py
```

Both scripts require only the Python 3 standard library and exit with code `0`.

## Provenance and licensing

See [`DATA_PROVENANCE.md`](./DATA_PROVENANCE.md) for exact MassIVE accession details, GNPS and raw-run MS2 verification notes, and licensing (`CC0 1.0` for `MSV000083353`; `CC BY 4.0` for Noor et al. 2014).
