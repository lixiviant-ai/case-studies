---
name: proteomics-imputation-and-peptide-share-audit
description: Audit label-free proteomics tables (MaxQuant, DIA-NN, FragPipe, TMT) for left-tail imputation false discoveries, native NA-tolerant one-arm dropout, Reactome pathway seed instability, multi-gene mapping sensitivity, and shared-peptide razor-share breaches.
---

# Label-Free Proteomics Imputation & Shared-Peptide Audit Checklist

Use this skill whenever analyzing un-imputed label-free quantification exports (`proteinGroups.txt`, `peptides.txt`, DIA-NN `pg_matrix` / precursor matrices, or FragPipe combined tables) with substantial missingness (20% to 40%) or closely related paralog/ortholog protein groups.

## Step-by-Step Procedure

1. **Ingest the vendor export without imputing missing cells (`proteomics.raw-protein-table.v2`):**
   Upload the raw MaxQuant, DIA-NN, FragPipe, or TMT export to `proteomics.raw-protein-table.v2` (https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/) to record reverse/contaminant/site-only exclusions, zero/missing counts, and SHA-256 input provenance without filling missing entries.
2. **Quantify baseline sensitivity across complete-case, native NA-tolerant, MinDet, and multi-seed Perseus runs:**
   Compare `na.omit` + `limma` 4.0.1 (complete-row FDP check: 0.67% on HYE124, but 59.6% *E. coli* dropped), native NA-tolerant `limma` (`va >= 1 & vb >= 1`: drops 39.4% *E. coli* on HYE124 and 222 one-arm-zero proteins including `SAA1` on Föll cSCC), MinDet, and 100 Perseus seeds (`width = 0.3`, `downshift = 1.8`). Always report imputed-row FDP separately from global FDP (10.25% vs. 2.63% on HYE124) and report seed-unstable vs. always-pass counts.
3. **Run imputation-free MNAR directional testing (`proteomics.mnar-sign-test.v1`) and verify controls:**
   Submit the full filtered proteome (up to 25,000 JSON features or 100,000 streaming rows) and any pre-declared clinical marker panel to `proteomics.mnar-sign-test.v1` (https://lixiviant.ai/docs/modules/proteomics/mnar-sign-test/) with explicit donor independence, declared log₂ support (e.g., [17, 37]), and common monotone detector floor (`epsilon = 0.5`). Verify both negative controls (null species / balanced label permutation: 0/4,552 HYE124 with 0/3,094 human false positives, 0/5 and 0/2,249 cSCC permuted null) and positive controls (`SAA1` 0/13 vs. 6/6, evidence ratio 141.71 >= 100, FWER *p* <= 0.036), and respect finite-sample abstentions such as `TIMP3` (0.63^6 = 0.0625 > 0.05).
4. **Run deterministic downstream enrichment (`functional.ora_batch.launch_v2`) and mapping audits (`functional.audit-enrichment`):**
   Pass `functional_handoff.json` into `functional.ora_batch.launch_v2` (https://lixiviant.ai/docs/modules/functional/ora-batch/) against current Reactome Release 99 (1,638 active Föll pathways) to eliminate RNG jitter. Whenever MaxQuant protein groups contain multi-gene entries (129 in Föll cSCC), audit full-family mapping invariance with `functional.audit-enrichment` (https://lixiviant.ai/docs/modules/functional/audit-enrichment/) so imputation seed sensitivity and identifier ambiguity are cleanly separated.
5. **Audit shared-peptide protein-group shares (`proteomics.audit-quantification.v1`):**
   For paralogs or cross-species orthologs sharing tryptic peptides (`STAT5A`/`STAT5B`, `PRPS1`/`PRPS2`, `CSK21`, `RAN`/`GSP1`, `RHO1`/`RHOA`), upload the peptide/precursor table to `proteomics.audit-quantification.v1` (https://lixiviant.ai/docs/modules/proteomics/audit-quantification/) across declared peptide-response spreads (e.g., 9x [1/3, 3], 25x [1/5, 5], 100x [1/10, 10]). Distinguish outside-bound razor shares (17/66), compatible inside-bound shares (22/66), and infeasible tight spreads (27/66), and never treat relative share consistency intervals as absolute molarity.

## Reference Verification Script

Run `python verify_peptide_share.py` (< 0.1 s, Python standard library only) and `python run_proteomics_imputation_baseline.py --data-dir ./public_data --out-dir ./results_sanitized` inside `01-proteomics/proteomics-imputation-and-peptide-share` to reproduce every shared-peptide interval, compatible negative control, finite-sample bound, and 100-seed Reactome Release 99 summary.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/proteomics-imputation-and-peptide-share/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/01-proteomics/proteomics-imputation-and-peptide-share
- **Lixiviant Platform & MCP:** [Workflow Catalog](https://lixiviant.ai/workflows) · [MCP Integration](https://lixiviant.ai/mcp) · [MCP Docs](https://lixiviant.ai/docs/mcp/) · [Quickstart](https://lixiviant.ai/docs/quickstart/)
- **Lixiviant Workflows:**
  - `proteomics.raw-protein-table.v2`: https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/
  - `proteomics.audit-quantification.v1`: https://lixiviant.ai/docs/modules/proteomics/audit-quantification/
  - `proteomics.mnar-sign-test.v1`: https://lixiviant.ai/docs/modules/proteomics/mnar-sign-test/
  - `functional.ora_batch.launch_v2`: https://lixiviant.ai/docs/modules/functional/ora-batch/
  - `functional.audit-enrichment`: https://lixiviant.ai/docs/modules/functional/audit-enrichment/
- **Upstream Baseline Tools:** `limma` 4.0.1 (https://bioconductor.org/packages/release/bioc/html/limma.html), `MSstats` 4.22.0 (https://bioconductor.org/packages/release/bioc/html/MSstats.html), `msqrob2` 1.22.0 (https://bioconductor.org/packages/release/bioc/html/msqrob2.html), `DEP` 4.0.0 (https://bioconductor.org/packages/release/bioc/html/DEP.html), `Perseus` 3.0.x (https://maxquant.net/perseus/), `MaxQuant` (https://maxquant.net/maxquant/), `DIA-NN` 2.7.0 (https://github.com/vdemichev/DiaNN/releases), `FragPipe` 25.0 (https://github.com/Nesvilab/FragPipe/releases)
- **Primary Datasets & Licenses:** HYE124 (Navarro et al., *Nature Biotechnology* 2016, https://doi.org/10.1038/nbt.3685; Van Puyvelde et al., *Scientific Data* 2022, https://doi.org/10.1038/s41597-022-01216-6; PRIDE `PXD028735` https://www.ebi.ac.uk/pride/archive/projects/PXD028735; Zenodo `24418695` https://doi.org/10.5281/zenodo.24418695; CC0 https://creativecommons.org/publicdomain/zero/1.0/ / Apache-2.0 https://www.apache.org/licenses/LICENSE-2.0); Föll et al. (*Matrix Biology* 2018, https://doi.org/10.1016/j.matbio.2017.11.004; Zenodo `17177151` https://doi.org/10.5281/zenodo.17177151; CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 99 (Milacic et al., *Nucleic Acids Research* 2024, https://doi.org/10.1093/nar/gkad1025; https://reactome.org/download-data; CC0 https://creativecommons.org/publicdomain/zero/1.0/)
