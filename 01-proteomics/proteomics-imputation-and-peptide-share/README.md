# Label-Free Proteomics: Imputation Seed Stability & Shared-Peptide Share Audit

Companion scripts, sanitized summary tables, dark-plate figures, and public API request templates for:

**[The Double Mirage in Label-Free Proteomics: Seed-Dependent Imputation Hits and Razor-Peptide Shares Outside Bounded-Response Limits](https://lixiviant.ai/analyses/proteomics-imputation-and-peptide-share/)**

## Quick 1-Second Verification (Zero Dependencies)

Verify the shared-peptide protein-share bounds for the human paralog pair `STAT5A`/`STAT5B` (25x breach plus 100x compatible control), the cross-species ortholog chimeras `CSK21` yeast/human (9x and 25x) and `RAN`/`GSP1` (100x), and the finite-sample `TIMP3` abstention check (0.63^6 = 0.0625 > 0.05) directly from verbatim HYE124 Sample A1 peptide intensities using Python's standard library alone:

```bash
python verify_peptide_share.py
```

Expected runtime: under 0.1 seconds (`rc = 0`). The script constructs explicit non-negative abundance and peptide-response assignments reproducing every measured peptide intensity to < 10^-15 relative error and confirms why MaxQuant's razor attributions (89.50% `STAT5A` / 10.50% `STAT5B`; 3.80% `CSK21` yeast; 98.52% `RAN` / 1.15% `GSP1`) fall strictly outside the feasible share intervals while `STAT5A` at 100x sits compatibly inside [7.71%, 91.18%].

## Full 100-Seed Imputation & Reactome Release 99 Pathway Audit

To reproduce the complete benchmark across complete-case `na.omit`, native NA-tolerant `limma` (at least 1 valid observation per condition, `va >= 1 & vb >= 1`), deterministic MinDet (1st percentile), and 100 random seeds of Perseus imputation (`width = 0.3`, `downshift = 1.8`) on HYE124 (`PXD028735` / Zenodo `24418695`, 2,426 missing cells across 4,552 filtered proteins) and Föll et al. (2018) (Zenodo `17177151`, 19 human cSCC donors, 2,257 filtered proteins) against Reactome Release 99 (1,638 active pathways):

```bash
pip install numpy scipy
# Download the open public files listed in DATA_PROVENANCE.md into ./public_data/
python run_proteomics_imputation_baseline.py --data-dir ./public_data --out-dir ./results_sanitized
```

## Summary of Audited Findings

- **HYE124 imputation lottery (4,552 proteins, 2,426 missing cells, BH <= 0.05):** 100 Perseus seeds + `limma` 4.0.1 yield 2.63% global FDP (28.5 mean 1:1 human FPs, range 21 to 37; 87 distinct Perseus human FPs, 90 in the Perseus and MinDet union; 424 seed-unstable proteins) masking **10.25% imputed-row FDP** (MinDet: 9.66%, 32 human FPs). Complete-case `na.omit` holds **0.67% FDP** (6/892) while discarding 59.6% (165/277) of filtered *E. coli* proteins; native NA-tolerant `limma` avoids synthetic draws yet still drops 39.4% (109/277) of *E. coli* proteins and hits 8.38% partial-row FDP (21 human FPs). Full-proteome `proteomics.mnar-sign-test.v1` makes **0/4,552 HYE124 calls (0/3,094 human false positives)** with zero imputed cells (`RABE1_HUMAN` single-protein control: 0/1, evidence ratio 4.77).
- **Föll et al. (2018) 19-donor cSCC & Reactome Release 99 (1,638 active pathways):** Native NA-tolerant `limma` drops 222 one-arm-zero proteins (9.8%) including `SAA1`. Across 100 Perseus seeds, 505 proteins flip vs. 167 always-pass proteins, and **0 of 7** Reactome Release 99 pathways survive all 100 seeds (60/100 return zero hits; `R-HSA-1428517` passes 21/100; 167-gene invariant core BH *q* = 0.2780 to 0.8500). Auditing Seed 3 across all 129 multi-gene MaxQuant protein groups (1,645 R99 terms) via `functional.audit-enrichment` confirms **3/3 Seed 3 hits are mapping-invariant**, isolating RNG seed sensitivity as the sole cause. Full-proteome MNAR yields 0/2,351 (0/2,257) proteome-wide discoveries and 0/5 (0/2,249) on a balanced label-permuted null, while the pre-declared 5-marker RDEB panel confirms **`SAA1` up** (0/13 vs. 6/6, evidence ratio 141.71 >= 100, family-wise *p* <= 0.036, zero imputed cells) with deterministic handoff into `functional.ora_batch.launch_v2` (58 overlapping Reactome Release 99 terms) and finite-sample abstention on `TIMP3` (0.63^6 = 0.0625 > 0.05).
- **66 shared-peptide share audits on HYE124 `peptides.txt` (46,560 rows):** `proteomics.audit-quantification.v1` cleanly separates **17 outside-bound razor shares** across 5 complexes (`STAT5A`/`STAT5B`, `PRPS1`/`PRPS2`, `CSK21`, `RAN`/`GSP1` at 100x, `RHO1`/`RHOA`), **22 compatible inside-bound shares** (including `STAT5A` at 100x), and **27 infeasible tight spreads**.

## Repository Contents

- `verify_peptide_share.py`: Zero-dependency verifier for `STAT5A`/`STAT5B` (25x breach + 100x control), `CSK21` (9x/25x), `RAN`/`GSP1` (100x), and `TIMP3` finite-sample bounds (< 0.1 s).
- `run_proteomics_imputation_baseline.py`: Reproducible Python (`numpy`/`scipy`) 100-seed Perseus, MinDet, complete-case, and native NA-tolerant `limma` + Reactome Release 99 benchmark.
- `AGENTS.md` & `SKILL.md`: Autonomous agent guidance and step-by-step proteomics audit checklist.
- `DATA_PROVENANCE.md` & `sha256_manifest.json`: Exact accessions, licenses, DOIs, and SHA-256 digests.
- `results_sanitized/`: Sanitized CSV/JSON summaries across all baselines, controls, and workflow runs.
- `figures/`: Self-contained `lixfig.py` renderer (`render_figures.py`), dark-plate PNGs, path-outlined SVGs, and provenance manifests (`audit: []`).
- `requests/`: Sanitized public API request templates.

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
