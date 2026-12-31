# Why did my pathway lose significance with the same 32 hits?

Reproducible companion repository for the Lixiviant functional enrichment analysis [Why did my pathway lose significance with the same 32 hits?](https://lixiviant.ai/analyses/enrichment-background-same-hits/).

This study audits why identical pathway hit counts (**32 of 74** projected members in Reactome Release 98 **PI3K/AKT Signaling in Cancer**, R-HSA-2219528, from 113 raw GMT symbols) yield a BH-adjusted p-value of **0.0279** in one setup and **0.1172** (or **0.1163** in a versioned R 4.6.2 / clusterProfiler 4.22.1 comparison) in another on eight paired human airway smooth muscle dexamethasone RNA-seq libraries from Himes et al. (2014) ([GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)). "PI3K/AKT Signaling in Cancer" is a Reactome database label applied to airway smooth muscle cells and establishes neither cancer biology nor pathway activation.

![Two-panel dark-plate chart of Reactome 98 over-representation calls on GSE52778 human airway smooth muscle DEGs (1,564 pathways, 5% BH cutoff). Panel A compares the same 32 of 74 hits in PI3K/AKT Signaling in Cancer (R-HSA-2219528) across four setups: full candidate background (N = 14,001, M = 1,564, expected 20.14 hits, BH 0.0279, 152 calls, cream circle), clusterProfiler 4.22.1 opt-in enrichment_force_universe = TRUE (N = 14,001, M = 1,552, BH 0.0277, 154 calls, teal diamond), clusterProfiler 4.22.1 default (N = 7,642, M = 1,552, expected 22.13 hits, BH 0.1163, 82 calls, coral square), and pathway-covered background (N = 7,642, M = 1,564, expected 22.13 hits, BH 0.1172, 82 calls, blue triangle) relative to a vertical dashed 5% BH cutoff. Panel B partitions the 152 pathways passing in at least one of 64 exhaustive mapping patterns (representing 3,145,728 legal single-symbol assignments): 79 pass both backgrounds always, 63 pass full-only always (including PI3K/AKT, curation cost 0), 7 depend on mapping in the full background only (including GPVI, curation cost 2), and 3 depend on mapping in the covered background only, with 1,412 pathways missing both backgrounds in all 64 patterns.](figures/enrichment-background.png)

## Key Empirical Findings

1. **Background narrowing removes 70 of 152 calls, and no permitted remapping restores any of them.** Under reference mapping `m000111` (LOC101927057, ADAMTSL4-AS1, CACNA1C, RUNX1, PLCB1, and PLCG2 across the 6 active hubs in `results/choices.csv`), 13,919 mapped Ensembl features yield 14,001 distinct candidate symbols (3,811 selected, 27.2%, expected 20.14 hits in R-HSA-2219528). Narrowing to the 7,642 pathway-covered symbols (2,285 selected, 29.9%, expected 22.13 hits; removing 6,359 symbols outside this retained Reactome 98 collection, 1,526 selected or 24.0%) shifts R-HSA-2219528 raw p from 0.00212 to 0.00989 and BH-adjusted p from 0.02788 to 0.11718 across M = 1,564 pathways (152 vs. 82 passing, all 82 inside the 152). Across all 64 permitted single-symbol combinations (3,145,728 legal org.Hs.eg.db 3.24.6 assignments), none of the 70 lost pathways ever passed on the covered background: 63 stayed full-only in all 64 patterns, and the other 7 could only lose passing status on the full background too.
2. **Versioned R 4.6.2 / clusterProfiler 4.22.1 comparison (`run_r_baselines.R`, `results/r_session_info.txt`).** Under default `enrichment_force_universe = FALSE` (enrichit 0.2.8, DOSE 4.8.0), `enricher()` automatically intersects `universe` and `gene` with `TERM2GENE` (N = 7,642, n = 2,285) and drops 12 zero-overlap pathways (`Count > 0`) before BH (M = 1,552), giving BH = 0.11628 and 82 calls. Under opt-in `options(enrichment_force_universe = TRUE)` (Yu, 2026), it preserves N = 14,001 and n = 3,811 across M = 1,552, giving BH = 0.02767 and 154 calls (adding R-HSA-2032785 and R-HSA-5669034; 72 full-only losses vs. 70 at M = 1,564). To recompute BH over all 1,564 declared terms from an unfiltered `as.data.frame()` table, run `p.adjust(p_nonzero, method = "BH", n = 1564)`.
3. **Non-local BH rank shifts and unit-cost pinning on boundary pathways.** Across the 64 patterns, 79 pathways pass both backgrounds always, 63 pass full-only always, 7 depend on mapping in full only, 3 depend on mapping in covered only, and 1,412 miss both always (65 to 70 calls change in any single pattern; 73 is the union across patterns). On GPVI-mediated activation cascade (R-HSA-114604, 11 of 19 hits, raw p = 0.00470553), flipping off-pathway `ENSG00000159216` from LOC100506403 (`m000001`) to RUNX1 (`m000101`) lifts Regulation of RUNX1 Expression and Activity (R-HSA-8934593) from 10 to 11 of 18 hits, moving GPVI from rank 147 to rank 148 (BH 0.0500643 to 0.0497260). Under unit-cost reference pinning from `m000111`, 0 fixed choices preserve PI3K/AKT on the full background (and cannot restore the covered call) vs. 2 fixed choices for GPVI (PLCG2 together with RUNX1 or PLCB1).
4. **Abundance sensitivity on the 13,837 one-to-one subset (3,790 selected; 7,617 / 2,281 covered).** Pooled-CPM quartile selection rates rise from 15.7% (Q1) through 24.6% (Q2) and 30.0% (Q3) to 39.3% (Q4). Conditioning within 2, 4, or 8 abundance bands shifts full one-to-one calls from 143 to 75, 69, and 67 (and covered calls from 79 to 67, 67, and 60, where 2- and 4-band runs share 66 of 67 IDs: dropping R-HSA-9820460, adding R-HSA-1483206). Uniform vs. 4-band full runs change 76 IDs (68 retained, 75 lost with 59 overlapping the 64 one-to-one background losses, 1 gained: TNFs R-HSA-5669034). Fifty-eight pathways pass all 136 exploratory checks ([results/shortlist_58.csv](results/shortlist_58.csv), including stable example Extracellular matrix organization R-HSA-1474244) with no separate 5% FDR guarantee; because pooled CPM uses the same eight libraries, stratification measures abundance sensitivity rather than establishing false positives.

![Four-panel dark-plate chart of abundance-stratified enrichment sensitivity on the 13,837 one-to-one GSE52778 genes (3,790 selected, 1,564 Reactome 98 pathways, 5% BH cutoff). Panel A shows selection share rising monotonically across pooled-CPM abundance quartiles: 15.7% (Q1), 24.6% (Q2), 30.0% (Q3), and 39.3% (Q4). Panel B compares total passing calls across 1, 2, 4, and 8 abundance bands: full one-to-one (13,837 genes, cream solid circles) drops from 143 to 75, 69, and 67, while pathway-covered one-to-one (7,617 genes, blue dashed triangles) drops from 79 to 67, 67, and 60, with the two 67-call runs sharing 66 pathway IDs. Panel C decomposes the uniform (143) versus 4-band (69) full one-to-one calls by pathway ID: 75 uniform-only calls lost (59 overlapping the 64 calls lost under the covered background), 68 retained, 1 gained (TNFs bind their physiological receptors, R-HSA-5669034), and 1,420 missing both (76 changed calls). Panel D traces four focal pathways across 1, 2, 4, and 8 bands on aligned log scales against the 5% BH cutoff: PI3K/AKT (R-HSA-2219528, cream circles) rises from 0.0301 to 0.1656 at 4 bands, Signaling by VEGF (R-HSA-194138, coral squares) rises from 0.00357 through 0.0479 at 2 bands to 0.13683 at 4 bands, TNFs bind receptors (R-HSA-5669034, teal diamonds) moves the opposite direction from 0.05380 to 0.03468, and the stable example Extracellular matrix organization (R-HSA-1474244, blue triangles in the lower aligned scale) remains below 10^-4 across all 136 settings alongside 58 exploratory shortlist pathways.](figures/enrichment-abundance.png)

## Four Evidence Layers (Kept Strictly Separate)

1. **Offline Python reference calculations (no network or API credentials):** Standard-library scripts `verify_files.py`, `reproduce.py`, and `check_batch_reply.py --self-test` (which tests the comparator against synthetic replies), plus `crosscheck.py` (SciPy and NumPy parity across all 398,848 mapping, background, and family-size decisions and 12,512 stratified one-to-one decisions, including the 100-gene synthetic conditional probability 13,522,236/20,963,833, approximately 0.64502689):
   ```sh
   python -B verify_files.py
   python -B reproduce.py
   python -B check_batch_reply.py --self-test
   python -m pip install -r requirements-checks.txt
   python -B crosscheck.py
   ```
2. **Versioned R comparison (`run_r_baselines.R` and `results/r_session_info.txt`):** Archived under R 4.6.2 (`clusterProfiler` 4.22.1, `enrichit` 0.2.8, `DOSE` 4.8.0); restores `options(enrichment_force_universe = ...)` after running and compares unfiltered 1,552-row tables against base R `phyper` and `p.adjust`:
   ```sh
   Rscript run_r_baselines.R . results
   ```
3. **Archived local workflow checks (`results/workflow_verification_summary.csv`):** Records 17 completed or partial local release-code checks plus 1 covered-background abstention (18 local executions total), alongside 1 separate deliberate `upload.v1` intake refusal check, with per-input SHA-256 prefixes. These rows document local release-code verification rather than deployed HTTP service jobs; see [DATA_PROVENANCE.md](DATA_PROVENANCE.md) for versioned option notes.
4. **Public self-service workflows:** Inspect [Custom ORA Batch](https://lixiviant.ai/docs/modules/functional/ora-batch/) (with illustrative single-background payloads `examples/batch_full.json` and `examples/batch_covered.json`), [pricing](https://lixiviant.ai/pricing/) (free upfront quote before deciding whether to run), and [input terms](https://lixiviant.ai/terms/).

To rebuild `figures/enrichment-background.png` and `figures/enrichment-abundance.png` directly from `results/*.csv`, see [figures/README.md](figures/README.md). To reconstruct `inputs/bands.tsv` and verify the bounded upstream expression filter, see [DATA_PROVENANCE.md](DATA_PROVENANCE.md).

## Repository Inventory

| Path | Role |
| :--- | :--- |
| `inputs/` | Frozen study inputs (`universe.tsv`, `query.tsv`, `mapping.tsv`, `pathways.gmt`, `bands.tsv`, `request.json`) |
| `examples/` | Illustrative single-background `functional.ora_batch.launch_v2` payloads (`batch_full.json`, `batch_covered.json`) |
| `results/paired_terms.csv` | All 1,564 Reactome 98 pathways: `m000111` full vs. covered p/BH, pattern counts, and min/max bounds |
| `results/patterns.csv`, `choices.csv`, `pattern_masks.csv` | Exhaustive 64-pattern sweep, 6 active binary hub choices, and bitmasks (all 1,564 vs. nonzero 1,552) |
| `results/focal_terms.csv` | Five focal pathways across both backgrounds and all 64 patterns (compare `m000001` vs. `m000101` for GPVI) |
| `results/strata_terms.csv`, `strata_counts.csv`, `strata_rates.csv` | One-to-one (13,837 full, 7,617 covered) uniform and 2-, 4-, and 8-band stratified results and quartile rates |
| `results/size_rule_check.csv` | Sensitivity check after reapplying the 10-member floor (1,560 terms; 4 projected sets drop to size 9) |
| `results/decision_ledger.csv`, `shortlist_58.csv`, `summary.json` | Combined 136-setting classification ledger, exploratory 58-pathway shortlist, and summary totals |
| `results/r_baseline_comparison.csv`, `r_session_info.txt`, `upstream_versions.json` | Versioned R 4.6.2 and clusterProfiler 4.22.1 comparison table, captured `sessionInfo()`, and tool versions |
| `results/workflow_verification_summary.csv` | Archived local workflow verification table (17 completed/partial + 1 abstention + 1 intake refusal check) |
| `results/citations_verified.json` | Crossref-verified metadata for all 13 cited primary references |
| `figures/` | Self-contained dark-plate renderer (`render_figures.py`, `lixfig.py`), PNG/SVG/JSON outputs, and alt-text guide |
| `SHA256SUMS.txt`, `sha256_manifest.json` | Complete SHA-256 digests verified by `verify_files.py` |

## References & Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflow Documentation:**
  - `functional.ora_batch.launch_v2` (1 credit): https://lixiviant.ai/docs/modules/functional/ora-batch/
  - `functional.audit-enrichment` (5 credits): https://lixiviant.ai/docs/modules/functional/audit-enrichment/
  - `functional.ora-robust.v2` (5 credits): https://lixiviant.ai/docs/modules/functional/ora-robust/
  - `functional.curation.v1` (5 credits): https://lixiviant.ai/docs/modules/functional/curation/
  - `functional.joint-enrichment.v1` (5 credits, reference-only, not executed in this study): https://lixiviant.ai/docs/modules/functional/joint-enrichment/
- **Related Lixiviant Analyses:**
  - Identifier mapping enrichment flips: https://lixiviant.ai/analyses/identifier-mapping-enrichment-flips/
  - Paired airway donor expression: https://lixiviant.ai/analyses/airway-paired-donors/
  - GSEA and topGO BH FDR audit: https://lixiviant.ai/analyses/fgsea-gseapy-topgo-bh-fdr-audit/
- **Platform Entrypoints:** Workflow catalog (https://lixiviant.ai/workflows), MCP server (https://lixiviant.ai/mcp), pricing (https://lixiviant.ai/pricing/), input terms (https://lixiviant.ai/terms/)
- **Upstream Baseline Tools:** `clusterProfiler` 4.22.1 (https://bioconductor.org/packages/clusterProfiler/), `org.Hs.eg.db` 3.24.6 (https://bioconductor.org/packages/org.Hs.eg.db/), `DESeq2` (https://bioconductor.org/packages/DESeq2/), Reactome Release 98 (https://reactome.org/download-data), `SciPy` (https://scipy.org/), `NumPy` (https://numpy.org/)
- **Primary Dataset & License:** Himes et al. (2014), GSE52778 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778, DOI https://doi.org/10.1371/journal.pone.0099625, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Bioconductor `airway` (https://bioconductor.org/packages/release/data/experiment/html/airway.html); `org.Hs.eg.db` Artistic-2.0 (https://opensource.org/license/artistic-2-0)
