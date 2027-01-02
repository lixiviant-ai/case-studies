# Bulk RNA Expression vs. Cell Composition: Companion Repository

**Canonical analysis:** [https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/](https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/)  
**Primary Lixiviant workflow:** [`expression.audit.bulk` v1](https://lixiviant.ai/docs/modules/expression/audit-bulk/) (10 credits per hosted run; [quote guide](https://lixiviant.ai/docs/quotes/), [MCP integration](https://lixiviant.ai/docs/mcp/))

![Two panels on constructed immune mixtures. Left: in 4 GSE107011 donors, bulk CD8A rises 1.95x-2.06x (71.8-95.1 to 147.9-188.5 TPM) despite -25% within CD8 (10% to 30% CD8 RNA). Right: TIL10 curve crosses 1.000x at 22.47% CD8 RNA (1.123x at 20%, 0.750x at 30%); +/-2 pp bounds decrease (0.563-0.963x) while +/-3 pp spans 1 (0.478-1.082x).](figures/bulk-expression-composition-hero.png)

*Constructed bulk CD8A mixtures and fixed-baseline inversion bounds. Left: mixing naive CD8 and naive CD4 endogenous TPM profiles from 4 GSE107011 donors (9JD4, 925L, G4YW, DZQV) raises bulk CD8A 1.95× to 2.06× (71.8–95.1 to 147.9–188.5 TPM) when CD8 RNA share increases from 10% to 30% even though within-CD8 CD8A was reduced by 25%. Right: under the fixed TIL10 baseline at its constructed final bulk signal (122.49 TPM, 2.20× baseline), implied within-CD8 expression crosses 1.000× at 22.47% CD8 RNA (22.4721% to 4 decimals), giving an increase below that threshold (1.123× at 20%) and a decrease above it (0.750× at 30%); allowing independent error around both shares resolves a decrease at ±2 pp (0.563–0.963×) and spans equality at ±3 pp (0.478–1.082×).*

## What this companion contains

This repository stages the offline Python calculators, independent verification scripts, R differential expression replay script, dark-plate figure pipeline, and published derived summary tables behind the [Lixiviant analysis](https://lixiviant.ai/analyses/bulk-rna-expression-or-cell-composition/). Zero raw GEO or TIL10 matrices are redistributed here.

- **Headline constructed mixtures (`GSE107011`, Monaco et al. 2019):** Mixing sorted human naive CD8 and naive CD4 endogenous TPM profiles (58,219 human feature rows after dropping 92 `ERCC-` spike-in rows) across four donors (`9JD4`, `925L`, `G4YW`, `DZQV`) raises bulk `CD8A` 1.9531× to 2.0598× while within-CD8 `CD8A` falls 25% as CD8 RNA share moves from 10% to 30%. Across a 72-scenario software grid reusing those four donors, bulk `CD8A` rises in 17 of 24 imposed decreases, 20 of 24 unchanged cases, and 24 of 24 imposed increases.
- **Two-component share, bulk-reading, and paired-change sensitivity (`boundary.py`, `paired_change.py`, `new_checks/`):** On the separate fixed-background `TIL10` worked example (Finotello et al. 2019; bulk 55.6149 to 122.4935, B = 1.9925, R = 2.2472), implied within-CD8 abundance crosses equality at 22.47213157% CD8 RNA (~22.47%). Independent bounds at 8–12% and 28–32% resolve a decrease with exact bulk readings (0.5631–0.9633) or ±1% relative bulk error (0.5517–0.9832), become unresolved at ±2% bulk error (0.5405–1.0035; cutoff d_crit ≈ 1.8306%), and require symmetric share error strictly below e_crit ≈ 2.3183 pp per share. On the wider 7–13% and 27–33% box (0.4780–1.0816 unconstrained), a justified paired gain of 17–23 pp (strictly above 16.2138 pp) rules out every within-CD8 increase (13% to 30% gives 0.9739×).
- **Exploratory reference diagnostics (`new_checks/`):** Across four leave-one-donor-out `GSE107011` folds, all 24 distinct donor-by-composition non-target panel profiles (4 donors × 6 compositions, evaluated on 24-gene panels excluding `CD8A` and `CD8B`) fail compatibility even at padding level k = 0.25 (1.25× upper bound, e.g., `DZQV` `ENSG00000169508.6` at 617.7361 > 473.45371 TPM). Exploratory minimum-exclusion checks (`new_checks/panel_distance.csv`) show 18 of 24 panels require relaxing 3 to 9 markers (5 of 24 for `DZQV` (10% CD8, 0% NK)), whereas replacing unseen profiles with 3-donor training means keeps 72 of 72 compatible (`new_checks/compatible_control.csv`). On 13 observed PBMCs (median `CD8A` 131.01 TPM), equal-weight averaging of 28 reference means (69.29 TPM median abs. error) beats unweighted `scipy.optimize.nnls` (157.70) in 13 of 13 samples, while exploratory row scaling lowers median error to 40.08, 54.04, and 75.30 TPM (`new_checks/pbmc_context.csv`, `new_checks/pbmc_sensitivity.csv`).
- **Synthetic 256-gene 6v6 count audit (`count_example/`, `replay_counts.R`, `results/audit_bulk_per_gene.csv`):** Three opposing within-population histories share the identical multinomial count distribution across all 256 genes (66 shifted, 190 flat). R 4.6.2 DESeq2 1.54.1 calls 7 of 256 genes (`SYN_MARK` +1.166725 log2FC, adjusted p = 6.12 × 10⁻⁴⁵, a real bulk shift). In local compiled runs of [`expression.audit.bulk`](https://lixiviant.ai/docs/modules/expression/audit-bulk/) v1 (zero hosted jobs), `SYN_MARK` was the sole gene classified as certain without a signature (1 of 256; 21 possible) and 0 of 256 remained certain (same 21 possible gene IDs; `SYN_MARK` +1.1667 vs. +1.1634 predicted) once `signature.tsv` was supplied (`composition_unobserved_fraction` at 0.05 or 0.00, or transposed 2 × 256).

![Two panels on the TIL10 CD8A example (7-13% start, 27-33% end CD8 RNA; no-change line w1 = 2.2472 w0). Left: unconstrained share pairs fit both directions, from 13% to 27% (+8.16% higher) to 7% to 33% (52.20% lower; center 10% to 30% is 25% lower). Right: requiring a 17-23 pp paired gain cuts off both extreme corners so every remaining pair lies above the line (13% to 30% is 0.9739x, -2.61%).](figures/bulk-expression-paired-change.png)

*Paired-change sensitivity on the fixed-background TIL10 CD8A example (bulk 55.61 to 122.49, B = 1.9925; no-change boundary w1 = 2.2472 × w0). Left: across all share pairs in 7–13% and 27–33%, both within-CD8 directions fit, spanning the extreme corners 13% to 27% (+8.16% higher, 1.0816×) and 7% to 33% (−52.20% lower, 0.4780×), with the center 10% to 30% at 25% lower. Right: adding a paired gain bound of 17–23 percentage points cuts off both extreme corners (14 pp and 26 pp gains), placing every remaining valid pair strictly above the no-change line (worst surviving corner 13% to 30% yields 0.9739×, or −2.61%).*

## Quickstart reproduction

Install pinned Python dependencies with `python -m pip install -r requirements.txt` (`numpy==2.3.5`, `scipy==1.17.0`, `matplotlib==3.10.8`). The standard-library scripts (`verify.py`, `verify_bulk_expression_composition.py`, `boundary.py`, `paired_change.py`) also run before installing third-party packages.

### 1. Offline checks after installing the Python dependencies (no raw downloads needed)

```sh
python -B verify.py
python -B verify_bulk_expression_composition.py
python -B boundary.py
python -B paired_change.py
python -B paired_change.py --y0 55.614927298083906 --y1 122.493527536205238 --w0 0.07,0.13 --w1 0.27,0.33 --b 1.99249727130834 --change 0.16,0.16
python -B paired_change.py --y0 55.614927298083906 --y1 122.493527536205238 --w0 0.07,0.13 --w1 0.27,0.33 --b 1.99249727130834 --change 0.17,0.23
python -B test_controls.py
python -B count_demo.py --out rebuilt_counts
```

### 2. Full raw-data regeneration and exploratory checks

Download the two pinned upstream files listed in `sources.csv` (`GSE107011_Processed_data_TPM.txt.gz` and `TIL10_signature.txt`) into `raw/` and verify their SHA-256 digests:

```sh
python -B study.py --raw raw --out rerun
python -B crosscheck.py --raw raw --out rerun
python -B verify.py rerun
python -B verify_bulk_expression_composition.py --raw raw
python -B paired_change.py --out nc_rerun
python -B robustness.py --raw raw --out nc_rerun
python -B check_reference.py --raw raw --out nc_rerun
python -B compatible_control.py --raw raw --out nc_rerun
```

### 3. Independent R DESeq2 1.54.1 baseline

Requires R 4.6.2 and Bioconductor DESeq2 1.54.1 (`replay_counts.R` writes `deseq2_results.tsv`, `comparison.tsv`, `gene_check.tsv`, and `R_session.txt`):

```sh
Rscript --vanilla replay_counts.R count_example rrun
```

### 4. Re-render dark-plate figures

Set `LIXIVIANT_FONT_DIR` to a directory containing static Inter and Source Serif 4 TTF files and run:

```sh
python -B figures/render_figures.py
```

## Repository layout

- `boundary.py`, `paired_change.py`: Offline linear-mixture sensitivity calculators (share boxes, bulk-reading uncertainty, and paired-change bounds).
- `verify.py`, `verify_bulk_expression_composition.py`, `test_controls.py`: Standalone verifiers checking checksums, analytical bounds, all `results/*.csv` tables, all `new_checks/*.csv` exploratory tables, and synthetic count identities.
- `study.py`, `crosscheck.py`: Regenerates all nine primary `results/*.csv` tables and cross-checks point fits and reference envelopes from pinned `raw/` files.
- `robustness.py`, `check_reference.py`, `compatible_control.py`: Regenerates the seven exploratory `new_checks/*.csv` tables (paired-change bounds, bulk-reading ranges, PBMC scaling sensitivity, synthetic least-squares marker exclusion, minimum marker exclusion with mixed-integer optimization verification, and training-mean reference control).
- `count_demo.py`, `replay_counts.R`, `count_example/`: Synthetic 256-gene 6v6 count generator, R DESeq2 replay script, and staged input files (`count_example/latent_truth_DO_NOT_SUBMIT.tsv` is local verification metadata only and is never submitted to an API).
- `pilot/`, `results/`, `new_checks/`: Published summary tables, including `results/audit_bulk_summary.csv` (1 local R DESeq2 baseline plus 4 local compiled `expression.audit.bulk` v1 runs; 5 summary rows) and `results/audit_bulk_per_gene.csv` (all 256 genes).
- `figures/`: Dark-plate PNG/SVG figures, JSON manifests, `lixfig.py`, `render_figures.py`, `Captions.md`, and `README.md`.
- `reader_worksheet.md`, `DATA_PROVENANCE.md`, `AGENTS.md`, `SKILL.md`, `SHA256SUMS.txt`, `sha256_manifest.json`: Practitioner worksheet, provenance ledger, agent instructions, and SHA-256 manifests.

## Related Lixiviant analyses and documentation

- [Compositional normalization global shift (DESeq2 and edgeR)](https://lixiviant.ai/analyses/deseq2-edger-compositional-normalization-global-shift/)
- [Single-cell pseudobulk label double-dipping](https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/)
- [Airway paired-donor replication](https://lixiviant.ai/analyses/airway-paired-donors/)
- [`expression.audit.bulk` workflow docs](https://lixiviant.ai/docs/modules/expression/audit-bulk/) · [Quotes](https://lixiviant.ai/docs/quotes/) · [MCP docs](https://lixiviant.ai/docs/mcp/)

## Upstream references and reuse terms

Reuse terms apply per source: companion scripts are MIT-licensed; article prose and dark-plate figures are CC BY 4.0; Monaco et al. (2019, *Cell Reports*, [10.1016/j.celrep.2019.01.041](https://doi.org/10.1016/j.celrep.2019.01.041)) is CC BY 4.0 while [GEO GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011) is governed by the [NCBI GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html); Finotello et al. (2019, *Genome Medicine*, [10.1186/s13073-019-0638-6](https://doi.org/10.1186/s13073-019-0638-6)) is CC BY 4.0, [quanTIseq](https://icbi.i-med.ac.at/software/quantiseq/doc/) is BSD 3-Clause, and the `omnideconv/immunedeconv` wrapper is GPL-2+. Upstream method references: Love et al. (2014, [DESeq2](https://doi.org/10.1186/s13059-014-0550-8)), Virtanen et al. and SciPy 1.0 Contributors (2020, [SciPy](https://doi.org/10.1038/s41592-019-0686-2)), and Jin et al. (2021, [CARseq](https://doi.org/10.1038/s43588-021-00055-6)).
