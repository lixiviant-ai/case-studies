# Data Provenance and Licensing

This companion folder supports the canonical analysis [Why did 3,139 RNA-seq calls disappear when we left out one donor pair?](https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/). Every result table traces either to four checksum-pinned aggregate pseudobulk matrices from GSE96583 Batch 2 or to the synthetic 10-gene example in `scripts/toy.py` and the 8-row input in `examples/family.csv`. No raw GEO FASTQ/MTX archives, identifiable clinical records, or hosted API payloads are redistributed or uploaded.

## 1. Primary Public Dataset and Pinned Inputs

- **Primary Publication:** [Kang et al. (2018)](https://doi.org/10.1038/nbt.4042), *Nature Biotechnology* 36(1):89-94.
- **Public Accession:** [NCBI GEO GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), Batch 2 pooled control and IFN-beta-stimulated human PBMC samples (GSM2560248 and GSM2560249).
- **License and Terms:** Open NCBI GEO public dataset governed by [NCBI Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/). Repository code and documentation carry the companion repository license; upstream authors have not endorsed this reanalysis.
- **Cohort Composition:** 5,385 CD14+ monocytes (2,785 control, 2,600 stimulated; within the 6,984-cell monocyte boundary pool of the prior study) across 8 paired donors in donor order (Pairs 1 to 8): D101, D107, D1015, D1016, D1039, D1244, D1256, and D1488.
- **Pinned Upstream Matrices (`lixiviant-ai/case-studies` commit `61497b3f1d1135611f0cc9576b4fdbd479671489`):** Located in [`03-expression/scrna-pseudobulk-label-double-dipping/results`](https://github.com/lixiviant-ai/case-studies/tree/61497b3f1d1135611f0cc9576b4fdbd479671489/03-expression/scrna-pseudobulk-label-double-dipping/results) (see its [DATA_PROVENANCE.md](https://github.com/lixiviant-ai/case-studies/blob/61497b3f1d1135611f0cc9576b4fdbd479671489/03-expression/scrna-pseudobulk-label-double-dipping/DATA_PROVENANCE.md)). `scripts/reproduce.py` checks byte-level SHA-256 digests before parsing:

| Input CSV (16 samples by 10,029 genes) | SHA-256 | Role |
| :--- | :--- | :--- |
| `pseudobulk_baseline.csv` | `d12922ba8ef0a933cb6f3ac6be019c0ebc69f1e0e93651299e516454db3f0969` | Baseline 8-pair cohort and all 16 leave-one-pair-out runs |
| `pseudobulk_reassigned_jun_2pct.csv` | `f2eb9fb644bc171e80114a3935e9eba3105917007ede6f3bbdfcdcd957be1702` | Separate 8-pair 61-cell JUN boundary reassignment |
| `pseudobulk_reassigned.csv` | `3807d113c694dbff2195674870292fbaa9e7eec22a5135ab9f20dbe1d7027505` | Control 8-pair 74-cell CXCL16 reassignment |
| `pseudobulk_reassigned_cxcl16_5pct.csv` | `7082f10bfbcb8f457563efeca832d64916ae9d22aa1c0d275b4e73b0f659899c` | Control 8-pair 177-cell CXCL16 reassignment |

## 2. Software Verification and Baseline Parity

- **Primary Offline Engine:** Exact Python `Fraction` arithmetic verified 100% gene-by-gene against [SciPy 1.17.0](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html) (`permutation_test` with `permutation_type="samples"`, `np.sum`; `false_discovery_control` with `method="bh"`; [Virtanen et al., 2020](https://doi.org/10.1038/s41592-019-0686-2)) and [statsmodels 0.15.0](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html) (`multipletests` with `method="fdr_bh"`; [Seabold & Perktold, 2010](https://doi.org/10.25080/majora-92bf1922-011)). That parity spans 230,667 fixed-family decisions (170,493 main plus 60,174 reassignment) and 78,364 refiltered checks. Rebuilt tables match byte-for-byte across Python 3.13.5 / NumPy 2.4.0 / pandas 2.3.3 and the pinned NumPy 2.3.5 / pandas 2.2.3 environment in `requirements.txt`.
- **Prior Parametric Baselines:** Referenced strictly from the pinned prior study (`summary_double_dipping.csv` at commit `61497b3f`): [PyDESeq2 0.7.0](https://github.com/owkin/PyDESeq2) (3,324 calls; [Muzellec et al., 2023](https://doi.org/10.1093/bioinformatics/btad547)) and [R DESeq2 1.54.1](https://bioconductor.org/packages/DESeq2/) (3,221 calls; [Love et al., 2014](https://doi.org/10.1186/s13059-014-0550-8)).
- **Hosted Workflow Boundary:** All calculations here used ordinary p-value BH locally; human GSE96583 matrices were never submitted to any hosted workflow. Public contracts for [`expression.donor.inference`](https://lixiviant.ai/docs/modules/expression/donor-inference/) (5 credits per run; treats the sign law as a user declaration and includes alternative false-discovery decision modes documented on its workflow page) are referenced strictly as documentation for eligible non-clinical designs.

## 3. Shipped Tables and Synthetic Examples

| File | Scope | Description |
| :--- | :--- | :--- |
| `tables/omissions.csv` | Real data (m = 10,029) | Baseline and all 16 fixed/refit leave-one-pair-out runs in donor order (Pairs 1 to 8). |
| `tables/retention.csv` | Real data (m = 10,029) | Per-run range vs. all-8 intersections of original 3,139 calls (3,129 raw p < 0.05 and 2,420 at 1/64 min. across refits; 3,139 and 2,464 fixed). |
| `tables/tiers.csv` | Real data (m = 10,029) | Exact tie-group counts, required ranks, margins, and BH-adjusted fractions across all 23 runs. |
| `tables/refiltered.csv` | Real data (14-sample filter) | Eight refiltered omission families (9,497 to 9,923 genes; 78,364 checks; 0 BH calls). |
| `tables/controls.csv` | Arithmetic control | Upward 1/64 grid rounding and 15 vs. 16 appended p = 1 tests. |
| `tables/markers.csv` | Real data (11 named genes) | Direction counts, log2 differences, raw p, and BH-adjusted p across all 23 runs (11 named markers, including C1QB, ISG15, IFIT1, MX1, and STAT1). |
| `tables/reassignments.csv` | Real data (8 pairs) | Six fixed/refit runs for 61-cell JUN, 74-cell CXCL16, and 177-cell CXCL16 edits. |
| `tables/unchanged_losses.csv` | Real data (8 pairs) | All 196 genes losing BH status in `jun61_refit` with both unchanged raw p = 1/64 and all 16 raw counts identical (subset of 565 unchanged raw p and 206 unchanged counts; includes C1QB). |
| `tables/gene_tails.csv` | Real data (m = 10,029) | Per-gene integer two-sided tail counts across all 23 runs (divide `fixed1`-`fixed8` and `refit1`-`refit8` by 128; divide `full` and reassignment columns by 256) plus `refilter_mask`. |
| `examples/toy_*.csv`, `family.csv` | Synthetic | Ten-gene counterexample (7 pairs yield 0 or 4 calls) and 8-row `bh_margin.py` input example. |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/paired-donor-sign-flip-bh/
- **Companion Analyses:**
  - Pseudobulk label double-dipping: https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/
  - Four-pair airway donor limits: https://lixiviant.ai/analyses/airway-paired-donors/
  - Same-hits enrichment background: https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflows:**
  - `expression.donor.inference`: https://lixiviant.ai/docs/modules/expression/donor-inference/
  - `expression.complete.bulk`: https://lixiviant.ai/docs/modules/expression/complete-bulk/
  - `expression.audit.bulk`: https://lixiviant.ai/docs/modules/expression/audit-bulk/
  - `expression.intake`: https://lixiviant.ai/docs/modules/expression/intake/
  - `expression.complete.pseudobulk`: https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Primary Dataset & Method References:** [Kang et al. (2018)](https://doi.org/10.1038/nbt.4042), [NCBI GEO GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) ([NCBI Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)), [Benjamini & Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x), [Benjamini & Yekutieli (2001)](https://doi.org/10.1214/aos/1013699998), [Winkler et al. (2014)](https://doi.org/10.1016/j.neuroimage.2014.01.060), [Oehlert Chapter 9](https://users.stat.umn.edu/~gary/book/RExamples/randomization-based-procedures.html), [Love et al. (2014)](https://doi.org/10.1186/s13059-014-0550-8), [Muzellec et al. (2023)](https://doi.org/10.1093/bioinformatics/btad547), [Virtanen et al. (2020)](https://doi.org/10.1038/s41592-019-0686-2), [Seabold & Perktold (2010)](https://doi.org/10.25080/majora-92bf1922-011)
