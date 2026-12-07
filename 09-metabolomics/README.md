# Metabolomics case studies

Does the direction of an LC–MS change hold across the calibration range?

- [Peak area rose while concentration fell—settled by chromatographic shift](lcms-suppression-sign-reversals/): On volumetric NIST SRM 1950 human plasma + tomato mixtures in MassIVE `MSV000083353`, cutting tomato volume 25% (`−0.415 log₂FC`) causes both MS2-verified `[M+H]+` peaks of `DG(18:3/18:3)` (`m/z 613.484`) to rise across all three `C18` replicates (`+0.33` and `+0.32 log₂FC`; `+0.15` and `+0.09` on clean replicates), while PQN flips pure-plasma `LysoPC(18:0)` upward `+0.73 log₂FC`. Using `C18` alone, Lixiviant flags both `DG(18:3/18:3)` peaks (`[−0.76, −0.18]` and `[−0.77, −0.19]`) and held-out same-vial `C18RTshift` restores 3-of-3 downward trajectories (`−0.22` and `−0.19`); on *E. coli* EMP glycolysis (Noor et al. 2014), uncorrected LC-MS flips `TPI` and `ALD` negative while Lixiviant verifies forward driving force (`+0.79 RT`, `+1.96 kJ/mol`) and isolates `DHAP + GAP` as the sole ¹³C calibration target. [Read the article](https://lixiviant.ai/analyses/lcms-suppression-sign-reversals/).

[Workflow documentation](https://lixiviant.ai/docs/modules/metabolomics/)
