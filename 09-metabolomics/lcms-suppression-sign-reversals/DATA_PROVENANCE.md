# Data Provenance and Governance

## Empirical LC-MS Mixture Benchmark (`MSV000083353`)

* **Repository & Accession:** MassIVE `MSV000083353` (`doi:10.25345/C5SK6S`)
* **Citation:** Tripathi, A. et al. *Nature Chemical Biology* **17**(2), 146–151 (2021), `doi:10.1038/s41589-020-00677-3`.
* **License:** `CC0 1.0 Universal` (Public Domain Dedication).
* **Instrument & Acquisition:** Bruker maXis II qTOF, positive-mode ESI, centroided `.mzML` files acquired on three chromatographic configurations of identical autosampler vials:
  * Primary discovery run (`C18`): `/v02/MSV000083353/peak/C18/` (`15` NIST+Tomato vials + `2` `Blank_resusp` controls).
  * Held-out validation run 1 (`C18RTshift`): `/v02/MSV000083353/peak/C18RTshift/` (`15` NIST+Tomato vials + `2` `Blank_resusp` controls).
  * Held-out validation run 2 (`C18polar`): `/v02/MSV000083353/peak/C18polar/` (`15` NIST+Tomato vials + `2` `Blank_resusp` controls).
* **Sample Selection & Governance:** Only pooled reference plasma (**NIST SRM 1950**, Simon-Manso et al., *Anal. Chem.* **85**, 11725–11731, 2013), **tomato extract**, their volumetric binary mixtures (`100/0`, `75/25`, `50/50`, `25/75`, `0/100`, all spiked with `0.5 µM` amitriptyline), and solvent resuspension blanks were retrieved or analyzed. Zero individual-donor fecal samples were accessed or included.
* **MS2 Spectral Verification & Anchor Independence:** Feature annotations were cross-referenced against public GNPS Feature-Based Molecular Networking task `044e981ff0d84246ae5c91ef3db643a8` (`MQScore >= 0.75`) and confirmed directly from MS2 product-ion spectra inside `C18_To-1_NIST-1_GC1_01_19442.mzML` and `C18_To_GA3_01_19465.mzML`:
  * `DG(18:3/18:3)` (`m/z 613.484`, `[M+H]+`, `RT 13.38` and `14.69 min`; GNPS match *di-γ-linolenin*): diagnostic fragments `m/z 335.254` (`[C18:3-MAG−H₂O+H]+`) and `261.221` (`[C18:3 acylium]+`). Higher plants synthesize α-linolenic acid (`18:3n-3`), and standard qTOF CID confirms two `18:3` acyl chains without resolving double-bond position or *sn*-1,2/*sn*-1,3 regioisomers.
  * Window 5 independent anchor **`DG(18:2/18:3)`** (`m/z 615.4983`, `[M+H]+`, `RT 14.14 min`, chromatographically resolved from both `DG(18:3/18:3)` peaks): directly MS2-verified via `m/z 597.489` (`[M+H−H₂O]+`), `337.273` (`[C18:2-MAG−H₂O+H]+`), `335.260` (`[C18:3-MAG−H₂O+H]+`), and `261.222` (`[C18:3 acylium]+`).
  * `0.5 µM` amitriptyline internal standard (`m/z 278.1903`, `[M+H]+`, `RT 3.80 min`): diagnostic fragments `m/z 191.086`, `218.110`, `233.133`.
* **Low-Injection Outlier Transparency:** On `C18`, replicate 1 of `0/100` (`C18_To_GA3_01_19427.mzML`) and replicate 1 of `100/0` (`C18_NIST_GA4_01_19419.mzML`) exhibit lower total signal across all ions. Both full-triplicate (`n = 3`) and clean-replicate (`r2,r3`) tables and audit inputs are preserved in this companion folder.

## Central-Carbon Thermodynamic Model (*E. coli* EMP Glycolysis)

* **Model Source:** Noor, E. et al. *PLOS Computational Biology* **10**(2), e1003483 (2014), `doi:10.1371/journal.pcbi.1003483` (`CC BY 4.0`).
* **Physiological Concentration Bounds:** Bennett, B. D. et al. *Nature Chemical Biology* **5**(8), 593–599 (2009).
* **Thermodynamic Conditions:** `pH = 7.5`, ionic strength `I = 0.25 M`, temperature `T = 298.15 K` (molar thermal energy `1` *$RT$* `= 2.479 kJ/mol`), 10 signed EMP glycolysis reactions (`HK`, `PGI`, `PFK`, `ALD`, `TPI`, `GAPDH`, `PGK`, `PGM`, `ENO`, `PYK`) with extracellular `GLC` (`10 mM`) and `PI` (`20 mM`) clamped, three ESI suppression windows (`2.0×`, `5.0×`, `3.0×`) anchored by `10×` dilution, `5%` in-source `ATP → ADP` hydrolysis, censored `BPG`, and unresolved triose-phosphate isomer pool `TP` (`DHAP + GAP`).
