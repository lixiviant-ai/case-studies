# Bulk Tumor VAF + Copy Number: Subclone Phylogeny & Purity Ambiguity

Companion code, sanitized summary tables, dark-plate figure scripts, and standalone zero-dependency verifier for the Lixiviant analysis:  
**[Same Bulk VAFs and Copy Numbers, Opposite Tumor Phylogenies and Purity Trajectories](https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/)**

![Bulk callers split 14 of 24 HGSOC clone pairs; live CCF audits separate forced calls from ties.](figures/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-hero.png)

## Key Finding

Standard bulk tumor deconvolution and phylogeny pipelines ([`PyClone-VI`](https://github.com/Roth-Lab/pyclone-vi) v0.2.0, [`Pairtree`](https://github.com/morrislab/pairtree) v1.0.1, [`CONIPHER`](https://github.com/McGranahanLab/CONIPHER) v2.2.0, [`Orchard`](https://github.com/morrislab/orchard), and [`PhyClone`](https://github.com/Roth-Lab/PhyClone) v0.8.0) return a single clustering, clone tree, or purity estimate under their declared priors. Auditing two open, independently ground-truthed cancer cohorts with live Lixiviant workflows separates edges forced by bulk data from exact ties:

- **Multi-region high-grade serous ovarian cancer (HGSOC `p2`, `p3`, `p9`; 13 biopsies, 9,956 SNVs; [Zenodo 15065504](https://zenodo.org/records/15065504), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)):** Even at ultra-deep targeted coverage (1,500× to 90,000×), `CONIPHER` (23/24), `Pairtree` (14/24 `wgs_t`, 12/24 `wgs`), `Orchard` (13/24 `wgs_t`, 11/24 `wgs`), and `PhyClone` (24/24) disagree on 14 of 24 ground-truth clone pairs (58.3%). Fresh `PyClone-VI` 0.2.0 merges 271/606 (44.7%, ARI 0.7802) of `p2` Clone E SNVs into Clone C under CLI default binomial settings and 217/606 (35.8%, ARI 0.8500; 277/606 = 45.7% at `ro2` purity 0.270) under recommended beta-binomial settings.
- **Live finite-sample ancestry (`phylo.tumor.clones`):** On `p2`, allowing *ESRRG* multiplicity in `[1, 2]` on its 3-copy major haplotype `(3,1)` leaves linear and branching relations with *GLIS3* tied at minimum separating CCF radius 0.0000 (fixing *ESRRG* `M = 1` raises branching radius to 0.1281). On `SJBALL022611` raw clinical reads, `cl5` vs. `cl6` ties linear and branching at 0.0000. Spatial and trunk positive controls lock cleanly (`p2` `B || C` >= 0.1439; `p9` `B || C` >= 0.1856 and `A -> B` on both 4/5 clean-purity sites and all 5/5 sites with `om1` purity box `[0.17, 0.70]`; `SJBALL022611` `cl1 -> cl5`), while a synthetic symmetric null leaves all three relations open at 0.0000.
- **Live copy-number intervals & somatic VCF + CNA audits (`variant.analyze_tumor_cna`):** On `p2` *ESRRG* (`ro1 -> ro2`, 95% Wilson VAF bands), stationary multiplicity strictly contracts (`[-0.4126, -0.0844]`, `ro1` CCF bimodal 43.8%–53.6% vs. 87.6%–100.0%), while a cross-region `m = 2 -> 1` switch opens expansion (`[+0.0519, +0.2694]`); positive control *GLIS3* strictly contracts across all 9 `m` in `{1, 2, 3}` pairs (`[-0.9748, -0.0837]`). Direct VCF + CNA segment auditing at exact `cn_tolerance="0"` flags 105/256 (41.0%; 104/256 = 40.6% pure top-depth of 5,060; 119/256 at default `0.1`) `p2 ro1` SNVs as multiplicity-aliased even with ASCAT BAF, whereas exact diploid `(1,1)` BAF drops `SJBALL022611 R1` aliasing from 80/103 (77.7%) to 0/103 (0.0%; 59/103 at default `0.1`), collapses the 2-clone atlas from 10 to 1 (`p2`: 21 to 15), and tightens single-locus `s0` arm-level cnLOH CCF change from `[-0.5358, +0.5450]` to `[-0.0810, +0.0992]` (pooled 62-SNV genome-wide UPD upper bound: `[-0.5074, +0.5184]` to `[-0.0248, +0.0465]`).
- **Longitudinal B-ALL cohort & 72-channel shared-trunk verifier:** Across 14 longitudinal pediatric B-ALL patients ([`morrislab/orchard`](https://github.com/morrislab/orchard), [MIT](https://opensource.org/license/mit)), 9 of 14 (64.3%) carry exact clinical-draw ties (9/99 = 9.1% linear; 12/31 = 38.7% branching). Standalone `verify_bulk_vaf_alias.py` independently verifies three 3-clone shared-trunk (`M_trunk >= 1`) counterexample pairs across 72 bulk channels (`p2` 27-channel linear vs. branching, `SJBALL022611` 27-channel diploid linear vs. branching, and `SJBALL022611` 18-channel −46% purity drop vs. +48% surge ending at 67.5% at `R2`) to 0.000000 residual.
- **Loss-aware Dollo clades (`phylo.tumor.sc_cna`) & assay selection (`variant.design_distinguishing_assay`):** At 512 markers (`CCF >= 0.30`, 5% false-intact error, loss budget 2), `phylo.tumor.sc_cna` resolves anatomical clades (`p2`: 2, `p3`: 2, `p9`: 3; synthetic star polytomy null: 0), noting its single-origin Dollo scope limit on polyclonal bulk mixtures (`p2` triggers a conflict at 0% error). `variant.design_distinguishing_assay` rejects bulk-only resequencing (500×–5,000×) and selects targeted single-cell DNA co-occurrence plus allele-specific BAF / phased CN at minimum relative cost 5 (cost 2 once BAF locks diploid `(1,1)`).

## 10-Second Offline Verification (No External Dependencies)

Run the standalone pure-Python verifier to confirm directly through the textbook bulk mixing equations that all three shared-trunk opposing pairs reproduce identical bulk mean copy numbers, BAFs, and VAFs (`Max |Delta| = 0.000000` across 72 total channels):

```bash
python3 verify_bulk_vaf_alias.py
```

## Full Baseline Reproduction

Third-party patient tables are not stored in this repository. Fetch and unpack them (including the six nested per-patient HGSOC archives) directly from Zenodo (`15065504`) and GitHub (`morrislab/orchard`) with SHA-256 verification, then run the baseline comparison script:

```bash
bash fetch_public_data.sh ./raw_public_data
python3 run_baseline.py --data-dir ./raw_public_data/extracted
```

## Directory Contents

- `verify_bulk_vaf_alias.py` — Pure Python 3 standard-library check of all three shared-trunk opposing scenario pairs (72 bulk channels).
- `fetch_public_data.sh` — Downloads, SHA-256-verifies, and unpacks (including nested HGSOC patient tarballs) the upstream HGSOC (`CC BY 4.0`) and B-ALL (`MIT`) archives.
- `run_baseline.py` — Reproduces the HGSOC 4-tool concordance table, 14-patient B-ALL longitudinal tie census, and optional `PyClone-VI` default vs. beta-binomial runs.
- `summary_tables/` — Sanitized CSV summaries (`hgsoc_tool_concordance.csv`, `pyclone_vi_default_vs_recommended.csv`, `ball_longitudinal_ties.csv`, `focal_loci_raw_read_counts.csv`, `alias_scenarios.csv`, `variant_tumor_cna_summary.csv`, `phylo_tumor_clones_summary.csv`, `phylo_tumor_sc_cna_summary.csv`, `variant_assay_design_summary.csv`).
- `figures/` — Deterministic `lixfig.py` script (`render.py`), dark-plate PNG + path-outlined SVG figures, JSON manifests, and panel documentation (`figures/README.md`).
- `DATA_PROVENANCE.md` — Verified dataset licenses, DOIs, SHA-256 checksums, and citations.
- `AGENTS.md` and `SKILL.md` — Quick orientation and reusable audit checklist for automated bioinformatics agents.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `PyClone-VI` v0.2.0 (`https://github.com/Roth-Lab/pyclone-vi`), `PhyClone` v0.8.0 (`https://github.com/Roth-Lab/PhyClone`), `CONIPHER` v2.2.0 (`https://github.com/McGranahanLab/CONIPHER`), `Pairtree` v1.0.1 (`https://github.com/morrislab/pairtree`), `Orchard` `main 5d19f32` (`https://github.com/morrislab/orchard`), `CALDER` v0.11 (`https://github.com/raphael-group/calder`), `Sequenza` 3.0.0 (`https://cran.r-project.org/package=sequenza`)
- **Primary Datasets & Licenses:** McPherson et al. (2016) / Hurtado et al. (2025), `Zenodo: 15065504` (`https://zenodo.org/records/15065504`, DOI `https://doi.org/10.5281/zenodo.15065504`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`); Waanders et al. (2020) / Kulman et al. (2024), `morrislab/orchard` `BALL.zip` (`https://github.com/morrislab/orchard`, DOI `https://doi.org/10.1371/journal.pcbi.1012653`, `MIT` `https://opensource.org/license/mit`)
