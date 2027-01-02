# Data Provenance and Licensing

This document records the exact upstream origins, licenses, file sizes, CSV row counts, and SHA-256 digests for all public inputs, integer weight files, rebuilt tables, and workflow request examples in this companion repository.

## Primary Sources and Licenses

- **Primary RNA-seq dataset:** Himes et al. (2014), *PLoS ONE* 9(6):e99625 (https://doi.org/10.1371/journal.pone.0099625), NCBI GEO `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778), CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Eight paired human airway smooth muscle RNA-seq libraries across four donors (untreated vs. dexamethasone). Archived gene selection of 3,811 symbols matches gene-level BH at or below 0.05 across 16,139 saved DESeq2 Wald p-values (distinct from default independent-filtered DESeq2 exports). Zero raw GEO count matrices are redistributed here.
- **Bioconductor airway reference:** Bioconductor `airway` experiment data package (https://bioconductor.org/packages/release/data/experiment/html/airway.html, LGPL >= 2 upstream R package; count tables derived from public GEO `GSE52778`, referenced via upstream Lixiviant companion commit `61497b3f1d1135611f0cc9576b4fdbd479671489`).
- **Pathway database snapshot:** Reactome Release 98 (Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223; Milacic et al., 2024, https://doi.org/10.1093/nar/gkad1025; https://reactome.org/download-data), CC BY 4.0 (https://reactome.org/license/). Projected to 1,564 human pathways of size 10 to 500 in the 14,001-symbol eligible universe under mapping `m000111`. Live Reactome ContentService returned Release 99 when checked on 2027-01-01; this companion intentionally retains frozen Release 98 to preserve exact BH lineage with upstream commit `61497b3f1d1135611f0cc9576b4fdbd479671489`. Zero Reactome pathway artwork is redistributed here.
- **Identifier mapping:** Bioconductor `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), Artistic License 2.0 (https://opensource.org/license/artistic-2-0).
- **Companion scripts and upstream record:** MIT License (`input/LICENSE-upstream.txt`, derived from upstream companion record https://github.com/lixiviant-ai/case-studies/blob/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/DATA_PROVENANCE.md).
- **Optional Python libraries:** Local SciPy verification (`compare_milp.py`, `check_milp.py`, `find_weights.py`) ran on `scipy==1.17.0` with `numpy==2.4.0` (later yanked on PyPI for a backward-compatibility bug). Recommended pins in `requirements-optional.txt` specify non-yanked `numpy==2.3.5` (BSD-3-Clause, https://numpy.org/), `scipy==1.17.0` (BSD-3-Clause, https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html), and `matplotlib==3.10.8` (PSF-compatible, https://matplotlib.org/), independently verified on Python 3.12.16 with `numpy==2.3.5`.
- **Methods comparator (descriptive only, not installed locally):** WebGestaltR 1.0.1 (CRAN 2026-08-05, LGPL, https://cran.r-project.org/web/packages/WebGestaltR/index.html; manual https://cran.r-project.org/web/packages/WebGestaltR/WebGestaltR.pdf; Liao et al., 2019, https://doi.org/10.1093/nar/gkz401; Elizarraras et al., 2024, https://doi.org/10.1093/nar/gkae456). Its `weightedSetCover` routine accepts caller-supplied costs, with inverse log significance shown as an example.

## Frozen Inputs (`sources.csv`) and Integer Weight Files

All 9 upstream files match commit `61497b3f1d1135611f0cc9576b4fdbd479671489` byte-for-byte. `input/ten_marks.json` holds the 339-mark weights for the 58-pathway shortlist, and `bounds.json` holds the integer bound weights checked by `audit_display.py` across the 58-, 82-, and 152-pathway families.

| File | Bytes | SHA-256 | Origin |
| :--- | ---: | :--- | :--- |
| `input/LICENSE-upstream.txt` | 1,077 | `b0d399b0c010d7452d9b8d941b82f0fe9d8048561076347cc9f8e50f5ccfc41b` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/LICENSE-upstream.txt) |
| `input/bands.tsv` | 340,183 | `490754bdfc5b016aebbf6ae091bbc5ad4ab5ddc737afbd3c41700ed1342b0fa7` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/inputs/bands.tsv) |
| `input/batch_full.json` | 844,724 | `19c4ca993235faffd036073f8ce40b5c5757fe22f90ceda2a6d2feeb83cf8268` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/examples/batch_full.json) |
| `input/choices.csv` | 236 | `4b10d1b4ace0c34c9a4376563e49c431887e13e73ad51c08dbf40bfcda6a71b2` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/choices.csv) |
| `input/decision_ledger.csv` | 127,525 | `3bc083dcf3669f415eb3e64e53c155605563fe90bb726656dbaac00e069e5252` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/decision_ledger.csv) |
| `input/paired_terms.csv` | 309,776 | `cefdc4cbc128d6a86f56d5165a8a15951e7bba11059341fb31acf976f0b8e341` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/paired_terms.csv) |
| `input/patterns.csv` | 2,967 | `5130bb435a19c07b36ca5a896a4763917a68973b92c4c947923c60d3d76e326d` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/patterns.csv) |
| `input/shortlist_58.csv` | 4,184 | `6ebfb3e722c7c0a522abc64a7ce4e94519563f90172e1e94a3f77f2393d162c1` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/shortlist_58.csv) |
| `input/strata_terms.csv` | 757,593 | `dd53aff4097da20d5d54a32191c3d52cb181c822cc8fdd11d62d928006272b4c` | [upstream commit 61497b3f](https://raw.githubusercontent.com/lixiviant-ai/case-studies/61497b3f1d1135611f0cc9576b4fdbd479671489/04-functional-enrichment/enrichment-background-same-hits/results/strata_terms.csv) |
| `input/ten_marks.json` | 16,061 | `9f422c30963b228e4a3089ffd255f39fb727513051c9d7005570fa83dcdad0ad` | Derived locally from frozen `shortlist_58.csv` (339-mark integer bound weights) |
| `bounds.json` | 43,364 | `0ff9802e4b9c953f47c444e1559812f1969ab05ab6108fbfa6687ccb7aeb5ecd` | Derived locally via `find_weights.py` (integer bound weights for 58, 82, and 152 families) |

## Rebuilt and Published Result Tables (`results/`)

Row counts exclude the CSV header line and were computed programmatically with Python `csv.reader`. Across all 29 CSV tables, `python -B replay.py` reproduces 19 core tables byte-identically, `python -B audit_display.py` reproduces 9 display-audit tables byte-identically (sharing byte-identical `shortlist.csv`), and `explain_pathways_local_summary.csv` plus `explain_pathways_decoded_panels.csv` summarize the 6 archived local release-build runs of `functional.explain-pathways.v1` (zero hosted jobs submitted).

| Table | Data rows | Columns | SHA-256 |
| :--- | ---: | ---: | :--- |
| `results/all_ten_row_maxima.csv` | 7 | 6 | `8439453661959029b1e5ec41ee67f1ac71d5f2e0e535fca63ea55c366e2d7752` |
| `results/baselines.csv` | 6 | 3 | `38374cba9a19084d0b4d2bd9206141025602f058702f479d689792181701ff55` |
| `results/baselines_extended.csv` | 9 | 11 | `3dd9ac68e2c84262954bd63f9b2af04570b92b7d5b0d4977ba41850e050e6aec` |
| `results/both_required.csv` | 3 | 6 | `0f4b4f26dfa18565fa3066c389e9faa2d4362e419b26a127746c5566c4f12c6b` |
| `results/carrier_swaps.csv` | 11 | 15 | `f397ba49e01876a54468206ff8dbab758c4d2dde9023a8e10aeb1995b732f869` |
| `results/challengers.csv` | 85 | 2 | `ceb04d23a275350a50c4c451aec321571ca6a388ddcbc2b3d3c051ca695cc6ec` |
| `results/eleven_at_least_913.csv` | 25 | 8 | `e466c714438cfd63087441f09e3ee2b9a58d14f8061f357530d97150b633fe91` |
| `results/explain_pathways_decoded_panels.csv` | 23 | 10 | `dfcabd5fd5f205826c38698a89cacb957dde6676550e9d91232324db22ffd4b8` |
| `results/explain_pathways_local_summary.csv` | 6 | 19 | `bd518f4258b334a13ba3346942450e71b3a108b004da171e90372cc162b1aa52` |
| `results/family_comparison.csv` | 6 | 13 | `05412dd092af6bc42e0e7b0ca0d5fd2ef794f5640da541f5b22b306eea97e133` |
| `results/family_gene_ledger.csv` | 3264 | 7 | `ba0d1e9080cbbedcd973a2642e8ceae88c775bb73b477c7c2f7919096873969d` |
| `results/frontier.csv` | 19 | 7 | `1a7e5cd7ecde27ce077bbd839947d6f91d0a28e990615a81facd774d3af9e146` |
| `results/full_cover_counts.csv` | 3 | 9 | `5b424e1008e2bf7352937070518783c462bc2904d32fe2988f24d7eac75781ba` |
| `results/full_cover_terms.csv` | 292 | 6 | `4b1ed47b46ebf125d64e7dd877ac37147a31a33c28a3bbdca7776f3bf529e48c` |
| `results/genes.csv` | 971 | 8 | `988ea651c4312e39ec421943b393410be38905daa0498cf3f00879e44d1d1eae` |
| `results/mark_counts.csv` | 58 | 4 | `916a58e03cdc0c12b2bb59ecea2ab38bf9d5723c898e466a05e2d03aa2f0166e` |
| `results/minimum_covers.csv` | 34 | 5 | `802dc3b13fc68eaa1ebd69c5c64382d7749af5148ee489cb83e375820c86d402` |
| `results/new_398.csv` | 398 | 2 | `cfa9c8165b31819046fca5851f49b2f1654ef2f92afa856c9f64f3468c4a2975` |
| `results/omitted_59.csv` | 59 | 2 | `4fa6a169aeea6a8055119533c764405e8fb6084428922bc6d2d0311df5e10ee6` |
| `results/pair_only.csv` | 8 | 1 | `cf6eca59af77744a379b858c87d4b4e6b0fc4e9db245feceecabd2edb737a88b` |
| `results/panels.csv` | 30 | 10 | `5db710cdc56244d4c088fb0f55fc51c6543263bc904b46afa8d29e8db8301b2a` |
| `results/pins.csv` | 4 | 9 | `de41bbbc5385983fa8d096dc3fe09534fe3cc892548f6b0d657711a2e99a31b8` |
| `results/request_targets.csv` | 6 | 9 | `48f765b0288dfc8793cd842262e789371a399488af299d2e10ee9e1d537e1b98` |
| `results/restore_59.csv` | 59 | 20 | `df52bd730d88f5f097f676aeabbc1e7918d99f24c07abcf73b20118e6547593b` |
| `results/sensitivity.csv` | 65 | 9 | `bb50c39ac263d74d47661fad98a3a30c7eb5b586aeff65d36511d77780adce8d` |
| `results/shortlist.csv` | 58 | 5 | `7e614c7377e68a15b79287f147067e5c0951d3da7231e1be853171e9dc56f83e` |
| `results/slack58_panels.csv` | 25 | 3 | `2b9896c8f88ea42a70a4a8a54ca2d75d9ce6c0ae71887944d73e8981cd6b526e` |
| `results/slack58_terms.csv` | 58 | 3 | `7f388f2a894a1cc506a9cad321679ecc59cc3397fa9e7e8079868166a4a56328` |
| `results/subsets.csv` | 5 | 5 | `f2cb2113d10eacb3d7b8fc3d2b945bf216d4146f01b5d87b96f8eda5cf45f17e` |

## Packaged Workflow Request Payloads (`examples/`)

All six JSON files conform to schema `lixiviant.functional.explain-pathways.request.v1` with unit pathway costs and `alternatives` set to 16.

| File | Terms | Active genes | Slack | SHA-256 |
| :--- | ---: | ---: | ---: | :--- |
| `examples/cover_152.json` | 152 | 1264 | 0 | `a731d2527edb72920e566ce8429ac0d9e35fdc48c22fe73451a4aa58ecf2f45b` |
| `examples/cover_58.json` | 58 | 971 | 0 | `0ef84895a69b10321b83b1eb25196bb72e1c5e3761072acd6ff8c34ca44f51ea` |
| `examples/cover_58_slack_1.json` | 58 | 971 | 1 | `7e5f7b0db942df492c030d05021844cd621ee54009f61414a166327052d6eff5` |
| `examples/cover_58_slack_58.json` | 58 | 971 | 58 | `9a829fd58b5cd28c8c2084844ddaab321b5455dbc2e1eb8e9ebc6364314d276f` |
| `examples/cover_58_slack_59.json` | 58 | 971 | 59 | `590589d7e4694f7cbed61a010cbba15d18383f25607d10917152c29dd816d365` |
| `examples/cover_82.json` | 82 | 1029 | 0 | `a8708261be0adaf0371d14fdbbdd128dfc2d3e11c60bebcf0c61e54f3a7ddd2f` |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/which-enriched-pathways-to-show/
- **Lixiviant Workflows:**
  - `functional.explain-pathways.v1`: https://lixiviant.ai/docs/modules/functional/explain-pathways/
  - Quotes & Pricing: https://lixiviant.ai/docs/quotes/
  - MCP Integration: https://lixiviant.ai/docs/mcp/
- **Upstream Baseline Tools:** SciPy 1.17.0 (`scipy.optimize.milp`, https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html), NumPy 2.3.5 recommended pin (https://numpy.org/), WebGestaltR 1.0.1 descriptive methods comparison only (https://cran.r-project.org/web/packages/WebGestaltR/index.html, LGPL)
- **Primary Dataset & License:** Himes et al. (2014), `GSE52778` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Reactome Release 98 (Ragueneau et al., 2026, https://doi.org/10.1093/nar/gkaf1223, https://reactome.org/download-data, CC BY 4.0 https://reactome.org/license/); `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/, Artistic-2.0 https://opensource.org/license/artistic-2-0)
