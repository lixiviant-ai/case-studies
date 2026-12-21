# Figures Provenance and Reproduction

Both dark-plate publication figures are rendered deterministically with `lixfig.py` (`plate` theme, `#060607` ground, `strict=True`, `audit == []`) directly from the sanitized summary tables and TSV inputs in the parent companion folder.

## Files

- `lcms-suppression-sign-reversals-hero.png`, `.svg`, `.json`: Wide hero figure (1600 x 900 px).
  - Panel A (`MS1 peak area across dilution`): plots replicate and mean MS1 EIC peak areas for `DG_18_3_18_3_pk2` (`m/z 613.484`) across `0_100`, `25_75`, `50_50`, and `75_25` from `../inputs/msv000083353_nist_tomato_c18.tsv` (standard `C18`, highlighting low-injection `r1` as a hollow circle) and `../inputs/msv000083353_c18rtshift_check.tsv` (orthogonal `C18RTshift`), alongside the linear volumetric step reference.
  - Panel B (`All-3 vs. clean r2,r3 on 0/100 to 25/75 step`): reads `DG_pk2_0_to_25` from `../suppression_audit_summary.csv` and `dg_pk2_*` breakdown rows from `../suppression_threshold_summary.csv`, comparing all-3 and clean `r2,r3` estimates symmetrically across Raw AUC, TIC, PQN, sequential run-order IS drift, 0.5 uM amitriptyline IS, Lixiviant `C18`-only concentration intervals, and orthogonal `C18RTshift`.
- `lcms-suppression-sign-reversals-thermodynamics.png`, `.svg`, `.json`: Square mechanism figure (1600 x 1600 px).
  - Panel A (`Near-equilibrium EMP steps`): reads `TPI`, `ALD`, `GAPDH`, `PGI`, `PGM`, and `ENO` from `../thermodynamic_mdf_summary.csv`, placing naive 50/50 MS1 plug-in and Lixiviant nominal raw-domain driving forces on separate vertical lanes per reaction so identical values near +1.90 RT remain un-occluded.
  - Panel B (`Pathway MDF across tiers and Stage-0 standard-affinity uncertainty`): reads `../produce_mdf_summary.csv`, `../thermodynamic_mdf_summary.csv`, and `../thermodynamic_dg0_sensitivity.csv` to separate naive 50/50 `metabocert.produce.mdf` (-5.35 kJ/mol), nominal raw-domain point (+1.99 kJ/mol), Stage-0 window-robust and optimistic bounds across 0.0 to +/-2.0 kJ/mol standard-affinity intervals (+4.58 to +2.58 and +4.73 to +2.73 kJ/mol), Stage-1 pooled and `metabocert.produce.mdf` (+4.75 kJ/mol), and the unconstrained physiological reference (+9.28 kJ/mol).

## Reproduce Locally

Set `LIXIVIANT_FONT_DIR` to a local folder containing static Inter (Regular, Medium, SemiBold) and Source Serif 4 (Regular) `.ttf` files, then run:

```bash
python render_figures.py
```

The script verifies `lixfig.audit(fig) == []` and writes PNG, path-outlined SVG, and SHA-256 JSON manifests into this directory.
