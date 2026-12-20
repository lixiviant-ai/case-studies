---
name: e2g-pathway-robustness-audit
description: Audit distal enhancer-to-gene pathway enrichment calls (Nearest-TSS, Top-1 ABC, multi-target ABC >= 0.02) against multi-gene pleiotropy and non-regulatory bystander peaks using full-catalogue GMT auditing and targeted perturbation prioritization.
---

# Distal Enhancer-to-Gene Pathway Audit Checklist

Use this skill whenever an ATAC-seq, H3K27ac ChIP-seq, or scATAC-seq analysis assigns distal regulatory elements (`>= 5 kb` from nearest TSS) to candidate target genes and reports Reactome, GO, or MSigDB pathway enrichment.

## Step-by-Step Procedure

1. **Build an unsupervised candidate link table without collapsing 1-to-1:**
   Combine each distal enhancer's Nearest-TSS gene, Top-1 ABC (or 3D contact) gene, and all candidate edges above an unsupervised score cutoff (for example `ABC >= 0.015`, retaining `141/152 = 92.8%` of K562 CRISPRi links) in a 3-column TSV (`enhancer_id`, `gene_id`, `score`) alongside your declared gene universe and untruncated distal background (`2,037` enhancers in K562).
2. **Disclose fair matched baselines side-by-side:**
   Record exact software versions (`ChIPseeker` 1.50.0, `Signac` 1.17.1, `HOMER` 5.1, `ABC` v1.1.2) and compare 1-to-1 Nearest-TSS, Top-1 ABC, and upstream default multi-target `ABC >= 0.02` on the same gene universe and full `.gmt` catalogue (e.g., Reactome Release 99, 655 pathways).
3. **Run full-catalogue pre-perturbation auditing (`epigenomics.e2g.robustness-audit.v1`):**
   Upload your declaration, scored `links` TSV, and full `pathways_gmt` file to `epigenomics.e2g.robustness-audit.v1` (`https://lixiviant.ai/docs/modules/epigenomics/e2g-robustness-audit/`).
   - Run `score_budgeted` (e.g., 10% global ABC score-loss budget) to rule out strictly null pathways across the full catalogue (`589/655` null in K562 with `0/655` premature enrichments) and inspect `summary.perturbation_design`.
   - Run `nominal_envelopes` with multi-target capacity (`<= 2` on multi-candidate peaks) and optional moderate-ABC bystanders (`max ABC < 0.08`) to separate disputed calls from unreachable nulls while keeping pleiotropic pathways reachable.
   - Run `robust_permutation` (`R = 5,000`) on the untruncated distal background pool to check whether active query enhancers concentrate in a pathway beyond local chromatin geometry.
4. **Separate bystander false positives from pleiotropic misses before designing follow-up CRISPRi:**
   Inspect high-scoring disputed pathways for non-regulatory bystander peaks (in K562, `95/214 = 44.4%` are bystanders driving `6/8` Nearest-TSS and `3/6` `ABC >= 0.02` false positives) and multi-gene enhancers (such as nested β-globin LCR HS2 regulating `HBE1`, `HBG2`, `HBG1`, `HBD`, and `HBB`).
5. **Verify positive controls, negative controls, and multiplicity scope:**
   Confirm positive controls on unsplit enhancers (multi-gene bundles and symmetric 1-target permutation), matched-size random enhancer negative controls (`0/655` calls), and housekeeping negative-control pathways (`q = 1.0000`). Clearly distinguish diagnostic-panel worst-case BH locking after partial curation (`K = 58` locks `3/3` true on the 12-pathway panel at `q <= 0.0493`; R99 `K = 57` locks `2/3`) from full-catalogue worst-case BH (`0/655` with `156` enhancers unresolved).

## Reference Verification Script

Run `python verify_e2g_audit.py` (~2 seconds, Python standard library only) and `python run_e2g_pathway_baseline.py` inside `06-epigenomics/enhancer-to-gene-pathway-mirages` to check every boundary assignment, full Reactome R99/R98 ORA table, bystander-removal control, and β-globin HS2 pleiotropy calculation.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/
- **Lixiviant Workflows:**
  - `epigenomics.e2g.robustness-audit.v1`: https://lixiviant.ai/docs/modules/epigenomics/e2g-robustness-audit/
- **Upstream Baseline Tools:** `ChIPseeker` v1.50.0 (`https://bioconductor.org/packages/release/bioc/html/ChIPseeker.html`), `Signac` v1.17.1 (`https://cran.r-project.org/package=Signac`), `HOMER` v5.1 (`http://homer.ucsd.edu/homer/`), `ABC-Enhancer-Gene-Prediction` v1.1.2 (`https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction`)
- **Primary Dataset & License:** Gschwind et al. (*Nature* 657, 179–190, 2026), `ENCSR998YDI` (`https://www.encodeproject.org/annotations/ENCSR998YDI/`, `EngreitzLab/CRISPR_comparison` v1.0.0 `https://github.com/EngreitzLab/CRISPR_comparison`, DOI `https://doi.org/10.1038/s41586-026-10781-4`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / MIT `https://opensource.org/license/mit`); `cthe4801/e2gscore` v0.1.0 (`https://github.com/cthe4801/e2gscore`, MIT); Reactome Release 99 & 98 (`https://reactome.org/download-data`, CC0 1.0 `https://creativecommons.org/publicdomain/zero/1.0/`)
