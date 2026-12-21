# Data Provenance and Governance

## Empirical LC-MS Mixture Benchmark (`MSV000083353`)

- **Repository & Accession:** MassIVE `MSV000083353` (https://doi.org/10.25345/C5SK6S, https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000083353)
- **Data Creators & Paper Attribution:** Acquired and submitted by L.-F. Nothias and the P. C. Dorrestein laboratory (2019) as the Bruker maXis II qTOF split of the Pyramid gradient-benchmarking dataset, serving as the qTOF companion to Q Exactive Orbitrap accession `MSV000083306` cited in Tripathi et al., *Nature Chemical Biology* 17(2), 146-151 (2021), https://doi.org/10.1038/s41589-020-00677-3.
- **License:** CC0 1.0 Universal Public Domain Dedication (https://creativecommons.org/publicdomain/zero/1.0/).
- **Instrument & Acquisition:** Bruker maXis II qTOF, positive-mode ESI, centroided `.mzML` runs across three chromatographic configurations of identical autosampler vials:
  - Primary discovery column (`C18`): `/v02/MSV000083353/peak/C18/` (15 NIST+Tomato vials plus 2 `Blank_resusp` controls; sequential acquisition IDs 19402 to 19481).
  - Orthogonal validation column 1 (`C18RTshift`): `/v02/MSV000083353/peak/C18RTshift/` (15 NIST+Tomato vials plus 2 `Blank_resusp` controls).
  - Orthogonal validation column 2 (`C18polar`): `/v02/MSV000083353/peak/C18polar/` (15 NIST+Tomato vials plus 2 `Blank_resusp` controls).
- **Sample Selection & Governance:** Only pooled reference human plasma (**NIST SRM 1950**, Simón-Manso et al., *Analytical Chemistry* 85(24), 11725-11731, 2013, https://doi.org/10.1021/ac402503m), tomato extract, their five volumetric binary mixtures (100/0, 75/25, 50/50, 25/75, and 0/100, all spiked with 0.5 uM amitriptyline), and solvent resuspension blanks were retrieved or analyzed. Zero fecal samples were accessed or included.
- **MS2 Spectral Verification & Regioisomer Scope:** Annotations were cross-referenced against GNPS Feature-Based Molecular Networking task `044e981ff0d84246ae5c91ef3db643a8` (Nothias et al., *Nature Methods* 2020, https://doi.org/10.1038/s41592-020-0933-6) and verified from raw `.mzML` MS2 spectra (`C18_To-1_NIST-1_GC1_01_19442.mzML` and `C18_To_GA3_01_19465.mzML`):
  - `DG(18:3/18:3)` (m/z 613.484, [M+H]+, RT 13.38 and 14.69 min; GNPS library match *di-gamma-linolenin*, MQScore = 0.87): diagnostic fragments m/z 335.254 ([C18:3-MAG-H2O+H]+) and 261.221 ([C18:3 acylium]+). Higher plants synthesize alpha-linolenic acid (18:3n-3), and standard qTOF CID confirms two 18:3 acyl chains without resolving double-bond position or *sn*-1,2/*sn*-1,3 regioisomers.
  - Window 5 chemically distinct anchor `DG(18:2/18:3)` (m/z 615.4983, [M+H]+, RT 14.14 min): MS2-verified via m/z 597.489 ([M+H-H2O]+), 337.273 ([C18:2-MAG-H2O+H]+), 335.260 ([C18:3-MAG-H2O+H]+), and 261.222 ([C18:3 acylium]+).
  - 0.5 uM amitriptyline internal standard (m/z 278.1903, [M+H]+, RT 3.79 min): MS2 fragments m/z 191.086, 218.110, and 233.133.
- **Low-Injection Spray-Dip Disclosure:** On `C18`, replicate 1 of 100/0 (`C18_NIST_GA4_01_19419.mzML`, NIST ions -0.60 to -1.09 log2, IS -0.97) and replicate 1 of 0/100 (`C18_To_GA3_01_19427.mzML`, tomato ions -0.62 to -2.01 log2, IS -1.87; 0/100 r1 vs. r2: DG `pk2` -0.63, IS -1.85, anchor -1.31 vs. clean mean -0.62, -1.87, -1.27) show partial signal attenuation. All baselines and workflow inputs are reported symmetrically for both all-3 and clean `r2,r3` (n = 2 vs. 3) replicates.

## Central-Carbon Thermodynamic Model (*E. coli* EMP Glycolysis)

- **Model Source & License:** Noor et al., *PLOS Computational Biology* 10(2), e1003483 (2014), https://doi.org/10.1371/journal.pcbi.1003483 (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/).
- **Physiological Concentration Bounds:** Bennett et al., *Nature Chemical Biology* 5(8), 593-599 (2009), https://doi.org/10.1038/nchembio.186.
- **Thermodynamic Reference Framework:** `equilibrator-api` 0.9.0 (Beber et al., *Nucleic Acids Research* 50(D1), D603-D609, 2022, https://doi.org/10.1093/nar/gkab1106).
- **Declared Model Conditions:** The network contains 21 species, 14 reactions, and 10 signed EMP steps (HK, PGI, PFK, ALD, TPI, GAPDH, PGK, PGM, ENO, PYK) at pH 7.5, I = 0.25 M, and T = 298.15 K (molar thermal energy RT = 2.479 kJ/mol), with GLC (10 mM) and PI (20 mM) clamped. The simulated assay applies three 10x-dilution ESI windows (2.0x, 5.0x, 3.0x), 5% in-source ATP to ADP hydrolysis, below-LOD censored BPG, and the unresolved triose-phosphate pool TP (DHAP + GAP). Standard-affinity intervals (`standard_affinity_rt_intervals`, 0.0 to +/-2.0 kJ/mol) apply strictly to Stage-0 retention-window-coupled MDF (`optimistic_mdf`, `window_robust_mdf`), whereas Stage-1 `pooled_mdf`, TP calibration, `metabocert.produce.mdf` checks, and `raw_joint_point` (+1.990 kJ/mol) use nominal standard affinities.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/lcms-suppression-sign-reversals/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/09-metabolomics/lcms-suppression-sign-reversals
- **Lixiviant Platform & MCP:** [Workflow Catalog](https://lixiviant.ai/workflows) · [MCP Integration](https://lixiviant.ai/mcp) · [MCP Docs](https://lixiviant.ai/docs/mcp/) · [Quickstart](https://lixiviant.ai/docs/quickstart/)
- **Lixiviant Workflows:**
  - `metabocert.workflow.lcms_to_thermodynamics`: https://lixiviant.ai/docs/modules/metabolomics/lcms-to-thermodynamics/
  - `metabocert.shared-drift.v1`: https://lixiviant.ai/docs/modules/metabolomics/shared-drift/
  - `metabocert.produce.mdf`: https://lixiviant.ai/docs/modules/metabolomics/produce-mdf/
- **Upstream Baseline Tools:** `MZmine` 4.11.15 (https://github.com/mzmine/mzmine), `xcms` 4.12.0 / Bioconductor 3.24 (https://bioconductor.org/packages/release/bioc/html/xcms.html), `MS-DIAL` 5.5.261105 (https://github.com/systemsomicslab/MsdialWorkbench), `MetaboAnalystR` 4.2.0 (https://github.com/xia-lab/MetaboAnalystR), `equilibrator-api` 0.9.0 (https://gitlab.com/equilibrator/equilibrator-api), `scipy` 1.18.1 (https://scipy.org/), `statsmodels` 0.15.0 (https://www.statsmodels.org/)
- **Primary Datasets & Licenses:** MassIVE `MSV000083353` (Nothias and Dorrestein lab, 2019; https://doi.org/10.25345/C5SK6S; https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000083353; CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/; qTOF companion to Orbitrap `MSV000083306` in Tripathi et al., *Nature Chemical Biology* 2021, https://doi.org/10.1038/s41589-020-00677-3); NIST SRM 1950 (Simón-Manso et al., *Analytical Chemistry* 2013, https://doi.org/10.1021/ac402503m); *E. coli* EMP glycolysis (Noor et al., *PLOS Computational Biology* 2014, https://doi.org/10.1371/journal.pcbi.1003483, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/; Bennett et al., *Nature Chemical Biology* 2009, https://doi.org/10.1038/nchembio.186)
