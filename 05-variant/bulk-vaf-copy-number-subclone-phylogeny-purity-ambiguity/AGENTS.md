# Agent Orientation: Bulk Tumor VAF + Copy-Number Ambiguity Study

- **Canonical analysis URL:** `https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/`
- **Live Lixiviant workflows:**
  - `variant.analyze_tumor_cna` (`https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/`) — Paired 95% Wilson CCF-change bounds (`paired_ccf`), 2-clone longitudinal/spatial atlases, and direct somatic VCF + CNA segment multiplicity-aliasing audits (pass explicit `cn_tolerance="0"` for locked integer diploid calls; default is `0.1`).
  - `phylo.tumor.clones` (`https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/`) — Multi-region raw-read & 95% Clopper-Pearson CCF ancestry auditing (minimum separating CCF radii for linear vs. branching relations).
  - `phylo.tumor.sc_cna` (`https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/`) — Loss-aware Dollo CNA clade reconstruction up to 512 markers (single-origin Dollo scope; use `phylo.tumor.clones` + `variant.analyze_tumor_cna` for polyclonal bulk mixing).
  - `variant.design_distinguishing_assay` (`https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/`) — Minimum-cost follow-up assay selection over candidate menus.
- **Quick check (stdlib only, <1 s):** `python3 verify_bulk_vaf_alias.py` (verifies 3 shared-trunk opposing pairs across 72 bulk channels to 0.000000 residual).
- **Full public baseline reproduction:** `bash fetch_public_data.sh ./raw_public_data` followed by `python3 run_baseline.py --data-dir ./raw_public_data/extracted`.
- **Sanitized result tables (`summary_tables/`):**
  - `hgsoc_tool_concordance.csv` — 24 HGSOC ground-truth clone pairs (`wgs_t` and `wgs`) across `CONIPHER`, `Pairtree`, `Orchard`, and `PhyClone`.
  - `pyclone_vi_default_vs_recommended.csv` — `PyClone-VI` 0.2.0 CLI default binomial vs. recommended beta-binomial clustering across HGSOC and B-ALL (`SJBALL022611` uses 84/103 clustered SNVs).
  - `ball_longitudinal_ties.csv` — 14-patient longitudinal pediatric B-ALL exact tie census.
  - `focal_loci_raw_read_counts.csv` — Raw read counts, Wilson/Clopper-Pearson 95% CIs, and copy numbers for focal loci.
  - `alias_scenarios.csv` — Three 3-clone shared-trunk opposing pairs verified across 72 channels.
  - `variant_tumor_cna_summary.csv` — Live 2-clone atlas, `paired_ccf`, and somatic VCF + CNA adapter runs (exact `cn_tolerance="0"` and default `0.1`).
  - `phylo_tumor_clones_summary.csv` — Live raw-read ancestry radii, positive controls, and symmetric null.
  - `phylo_tumor_sc_cna_summary.csv` — Live 512-marker Dollo LOH clades, 0%-error bulk conflict check, and star-polytomy null.
  - `variant_assay_design_summary.csv` — Bulk-only vs. 4-assay and post-BAF follow-up design runs.
- **Scope notes:**
  - In `paired_ccf`, `p2` *ESRRG* strictly contracts under stationary multiplicity (`[-0.4126, -0.0844]`); expansion (`[+0.0519, +0.2694]`) requires a cross-region `m = 2 -> 1` multiplicity switch.
  - Arm-level cnLOH applies to single locus `s0` (`chr1:10720029`); pooling 62 `cl1` SNVs across 20 chromosomes represents a genome-wide UPD bound.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `PyClone-VI` v0.2.0 (`https://github.com/Roth-Lab/pyclone-vi`), `PhyClone` v0.8.0 (`https://github.com/Roth-Lab/PhyClone`), `CONIPHER` v2.2.0 (`https://github.com/McGranahanLab/CONIPHER`), `Pairtree` v1.0.1 (`https://github.com/morrislab/pairtree`), `Orchard` `main 5d19f32` (`https://github.com/morrislab/orchard`), `CALDER` v0.11 (`https://github.com/raphael-group/calder`), `Sequenza` 3.0.0 (`https://cran.r-project.org/package=sequenza`)
- **Primary Datasets & Licenses:** McPherson et al. (2016) / Hurtado et al. (2025), `Zenodo: 15065504` (`https://zenodo.org/records/15065504`, DOI `https://doi.org/10.5281/zenodo.15065504`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`); Waanders et al. (2020) / Kulman et al. (2024), `morrislab/orchard` `BALL.zip` (`https://github.com/morrislab/orchard`, DOI `https://doi.org/10.1371/journal.pcbi.1012653`, `MIT` `https://opensource.org/license/mit`)
