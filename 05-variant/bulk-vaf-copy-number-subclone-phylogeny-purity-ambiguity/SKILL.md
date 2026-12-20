---
name: bulk-vaf-copy-number-subclone-ambiguity-audit
description: Audit bulk tumor VAF and copy-number subclone phylogenies, paired CCF trends, and purity trajectories to separate forced biological calls from structural multiplicity and cnLOH ties, and select minimum-cost follow-up assays.
---

# Bulk Tumor VAF & Copy-Number Subclone Ambiguity Audit Skill

Use this checklist when interpreting bulk multi-region or longitudinal tumor deconvolution results (`PyClone-VI`, `Pairtree`, `CONIPHER`, `Orchard`, `CALDER`, or `PhyClone`) before acting on linear-versus-branching lineage orders or purity/CCF trajectory shifts.

## Checklist

1. **Audit finite-sample clone ancestry directly from raw read counts (`phylo.tumor.clones`).**
   - Pass regional variant and total read counts together with declared purity intervals, total copy number, and full feasible mutant multiplicity ranges (`[1, major_cn]`) to [`phylo.tumor.clones`](https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/).
   - Check whether both linear descent and parallel branching sit at minimum separating CCF radius `0.0000` (as on HGSOC `p2` *ESRRG* vs. *GLIS3* with `M` in `[1, 2]` and diploid B-ALL `SJBALL022611` `cl5` vs. `cl6`). Never assume fixed `M = 1` on amplified haplotypes (`(3,1)` or higher) without checking multiplicity sensitivity.
   - Verify positive controls on spatially segregated clones (e.g., `p2` `B || C` and `p9` `B || C` / `A -> B`), widening any biopsy purity box where the upstream CNA caller conflicts with clonal driver VAFs (such as `p9` `om1` 0.1788 vs. *TP53* 0.6222).

2. **Audit paired CCF direction and somatic VCF + CNA multiplicity aliasing (`variant.analyze_tumor_cna`).**
   - Run [`variant.analyze_tumor_cna`](https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/) in `paired_ccf` mode on observed 95% Wilson VAF intervals to separate stationary-multiplicity contraction (`p2` *ESRRG* `[-0.4126, -0.0844]`) from cross-region multiplicity-switch expansion (`m = 2 -> 1`, `[+0.0519, +0.2694]`).
   - Distinguish single-locus arm-level cnLOH (`SJBALL022611` `s0` `[-0.5358, +0.5450]` without BAF tightening to `[-0.0810, +0.0992]` with `(1,1)` BAF) from genome-wide UPD across multi-chromosome pooled markers.
   - When running direct somatic VCF + CNA segment audits on locked integer diploid profiles, set `cn_tolerance="0"` explicitly alongside disclosing default `0.1` behavior (exact `(1,1)` BAF drops `SJBALL022611 R1` aliasing from `80/103` to `0/103`, whereas default `0.1` yields `59/103` because `floor(1 - 0.1) = 0`).

3. **Respect single-origin Dollo scope boundaries (`phylo.tumor.sc_cna`).**
   - Use [`phylo.tumor.sc_cna`](https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/) for single-cell CNA/SNV lineage tables or declared-error LOH clade checks (up to 512 markers). Do not assume zero-error single-origin Dollo trees hold on polyclonal bulk mixtures; keep bulk subclone ancestry on `phylo.tumor.clones` and `variant.analyze_tumor_cna`.

4. **Select the minimal distinguishing follow-up assay before spending on deeper bulk coverage (`variant.design_distinguishing_assay`).**
   - Evaluate candidate follow-up assays with [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/). Deeper bulk sequencing (500× to 5,000×) cannot break population-mean ties; pair allele-specific BAF / phased long-read CN (to resolve cnLOH purity swings) with targeted single-cell DNA co-occurrence (to settle linear vs. branching).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `phylo.tumor.clones`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-clones/
  - `phylo.tumor.sc_cna`: https://lixiviant.ai/docs/modules/phylogenetics/tumor-sc-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `PyClone-VI` v0.2.0 (`https://github.com/Roth-Lab/pyclone-vi`), `PhyClone` v0.8.0 (`https://github.com/Roth-Lab/PhyClone`), `CONIPHER` v2.2.0 (`https://github.com/McGranahanLab/CONIPHER`), `Pairtree` v1.0.1 (`https://github.com/morrislab/pairtree`), `Orchard` `main 5d19f32` (`https://github.com/morrislab/orchard`), `CALDER` v0.11 (`https://github.com/raphael-group/calder`), `Sequenza` 3.0.0 (`https://cran.r-project.org/package=sequenza`)
- **Primary Datasets & Licenses:** McPherson et al. (2016) / Hurtado et al. (2025), `Zenodo: 15065504` (`https://zenodo.org/records/15065504`, DOI `https://doi.org/10.5281/zenodo.15065504`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`); Waanders et al. (2020) / Kulman et al. (2024), `morrislab/orchard` `BALL.zip` (`https://github.com/morrislab/orchard`, DOI `https://doi.org/10.1371/journal.pcbi.1012653`, `MIT` `https://opensource.org/license/mit`)
