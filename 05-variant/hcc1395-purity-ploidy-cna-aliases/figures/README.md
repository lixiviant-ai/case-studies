# Figures: SEQC2 HCC1395 Purity-Ploidy and Copy-Number Alias Study

All figures are rendered directly from the sanitized tables in `../results/` and `../data/hcc1395_showcase_summary.json` using `lixfig.py` (`plate` theme, `#060607` ground, zero layout or contrast audit flags (`audit == []`), deterministic PNG + path-outlined SVG + JSON manifest exports, and symmetric margins within 72 px to 1527 px on 1600 px canvases).

## Re-Render Locally

```bash
cd figures
LIXIVIANT_FONT_DIR=/path/to/inter-and-source-serif-4 python3 -B render_figures.py
```

## Panel-to-Table Provenance

| Figure | Canvas | Panel | Source Table(s) |
| :--- | :--- | :--- | :--- |
| `hcc1395-purity-ploidy-dilution-hero.png` | 1600x900 | Panel A (Purity & WGD across dilutions) | `../results/dilution_purity_ploidy_comparison.csv`, `../data/hcc1395_showcase_summary.json` |
| `hcc1395-purity-ploidy-dilution-hero.png` | 1600x900 | Panel B (CNA aliasing & PyClone-VI flips) | `../results/tumor_cna_audit_summary.csv`, `../results/pyclone_ccf_flips.csv`, `../data/hcc1395_showcase_summary.json` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel A (Longitudinal delta CCF bounds) | `../results/longitudinal_purity_vs_cn_ties.csv` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel B (Idealized monoclonal aliases) | `../data/hcc1395_showcase_summary.json` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel C (Assay minimax risk & cost) | `../results/distinguishing_assays.csv` |

## Accessible Alt-Text

### `hcc1395-purity-ploidy-dilution-hero.png`

Two-panel dark figure of purity-ploidy divergence and downstream clonal flips across six real 30X SEQC2 HCC1395/HCC1395BL physical dilutions (100%, 75%, 50%, 20%, 10%, and 5% tumor DNA mass, corresponding to 100.0%, 66.3%, 39.6%, 14.1%, 6.8%, and 3.3% expected cellular purity for consensus ploidy 3.05). Panel A plots estimated cellular purity and whole-genome duplication (WGD) status for PURPLE 4.4 (teal circles with dashed candidate-purity intervals), FACETS 0.6.2 (coral squares with NA crosses placed in a separate lane below zero), and ASCAT 3.2.0 (blue triangles), where filled symbols denote WGD called and hollow symbols denote WGD lost. At 100%, 75%, and 50% DNA mass, all three callers track expected cellular purity with WGD intact. At 20% DNA mass (14.1% cellular), ASCAT jumps to 1.00 purity and 2.32 ploidy with WGD lost, FACETS inflates to 0.28 purity and 2.63 ploidy, and PURPLE estimates 0.16 purity and 3.10 ploidy across candidate range 0.15-0.27. At 10% DNA mass (6.8% cellular), PURPLE loses WGD at 0.15 purity and 1.84 ploidy, FACETS returns NA diploid 2.00, and ASCAT jumps to 1.00 purity and 4.79 ploidy (4.73 at 5% DNA) on the 17.85 Mb grid. Panel B shows horizontal bars for audited SNV multiplicity aliasing from variant.analyze_tumor_cna and downstream PyClone-VI 0.2.0 clonal flips (CCF >= 0.90, PURPLE versus ASCAT, hatched coral). Multiplicity aliasing rises from 25.0% (64 of 256) at 100% pure and 32.4% (83 of 256) on the narrow 50% band to 88.3% (226 of 256) on PURPLE's 50% candidate range, 95.7% (245 of 256) on PURPLE's 20% candidate range, and 100.0% (256 of 256) across the 20% cross-caller band. PyClone-VI clonal flips jump from 0.0% (0 of 500) at 50% DNA to 100.0% (500 of 500) at 20% DNA (flipping TP53 p.R175H from CCF 0.999 to 0.282) and 100.0% (242 of 242) at 10% DNA.

### `hcc1395-alias-longitudinal-assay-matrix.png`

Three-panel dark square figure showing longitudinal delta CCF bounds on real 30X SEQC2 HCC1395 dilutions, idealized monoclonal bulk-mixture aliases, and distinguishing assay minimax error rates. Panel A plots compatible min-to-max delta CCF intervals (without midpoint markers) across 50% to 20% SEQC2 dilutions for unanchored cross-caller purity envelopes (dashed blue, 0.28-0.78 to 0.14-1.00) versus orthogonally anchored purity bands (solid cream when excluding a -50% contraction, solid coral when still crossing -50%). The 100% pure TP53 self-control (22/22 reads) spans -0.1487 to +0.1487. On the deduplicated homogeneous CN=(2,0) four-locus clonal LOH pool (48/116 to 20/105 reads across two APC loci, FGFR1, and FAT1), the unanchored bound spans -0.8732 to +0.5791 (allowing false -50% contraction), while orthogonal anchoring tightens it to -0.2541 to +0.2365 and excludes -50%. Anchoring also excludes -50% on BRCA2 (min -0.2498), APC (min -0.3512), and NOTCH1 (min -0.3937), whereas single-locus 30X TP53 p.R175H (11/23 to 7/31 reads, unanchored -0.8861 to +0.6527, anchored -0.5154 to +0.4494) and the two-locus CN=(3,0) LOH pool (29/65 to 9/54 reads, anchored min -0.6162) still allow -50% at 30X depth. Panel B plots 4 canonical strict monoclonal shared-trunk explanations (out of 8 matching identical depth, BAF, and phasing in an idealized three-sample HCC1395-anchored model): low-sample cellular purity shifts 2.00x from 0.14 (Explanation A clonal WGD, BRCA2 share 71.43%) to 0.28 (Explanation B pre-WGD, BRCA2 share 35.71%), and BRCA2 tumor share swings 2.67x from 31.25% (Explanation D subclonal WGD) to 83.33% (Explanation C WGD-parent). Panel C compares illustrative noisy-channel minimax error rates from variant.design_distinguishing_assay on the 20% WGD alias: three 120X bulk short-read replicates stay tied at 50.0% (cost 12), three 85% phased long-read replicates drop error to 6.08% (cost 6), one 95% FISH ploidy probe drops error to 5.00% (cost 1), and three 95% FISH probes reach 0.725% (cost 3); deterministically, FISH (cost 1) plus phased long-read (cost 2) resolves both WGD and BRCA2 multiplicity at total cost 3 versus 5 for single-cell DNA.
