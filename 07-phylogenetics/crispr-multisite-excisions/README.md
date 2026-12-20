# Independent-Site Excision Illusions in Multisite CRISPR Lineage Recorders (KP-Tracer Audit)

Companion code, sanitized verification tables, and dark-plate figures for the Lixiviant analysis:
**[One Cas9 Excision, Three "Independent" Columns: How Flattened Cassette Matrices Fabricate Clades in CRISPR Lineage Tracing](https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/)**

![Two-panel dark-plate diagram comparing flattened independent-site encoding against physical Cas9 cassette mechanics on KP-Tracer mouse lung tumor 3505_Lkb1_T3 (136 cells, 12 cassettes; 50.6% physical excisions; 31.1% across all 133 tumors in Yang et al., Cell 2022, GSE191015). Panel A (left) shows four real cells (c1 to c4) across cassettes GCCTTCAATTCCAA (A:r1, A:r2, A:r3) and TTTCGTCGCTCTTC (B:r3), where a single 108-bp r1-r3 deletion (square mark) is copied across three columns in c1 and c2, giving flattened Cassiopeia 3.0.0 and Startle a 14 vs. 17 edit lead locking clade {c1, c2}; single-event collapse flips 36.7% of Cassiopeia 3.0.0 greedy clades (419 of 1,142 across 10 untruncated tumors, reaching 56.9% on 26-cassette 3703_NT_T2). Panel B (right) shows the physical cassette schematic where one 108-bp r1-r3 deletion overwrites ancestral r2=2D (diamond mark), tying History A ((c1,c3),(c2,c4)) with B:r3=3D (triangle mark) gained once and History B ((c1,c2),(c3,c4)) at 12 physical Cas9 events apiece; physical cassette auditing drops 359 flattened scar clade intervals (192 crossing conflicts) to 0 across the 10 tumors, with 0 of 109 in-scope tumors resolving clades.](figures/crispr-multisite-excision-cassiopeia-startle-hero.png)

## What This Companion Verifies

In three-target CRISPR-Cas9 lineage cassettes (`r1–r2–r3` per `intBC` in [Yang et al., *Cell* 2022](https://doi.org/10.1016/j.cell.2022.04.015), KP-Tracer [`GSE191015`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015) / [Zenodo 5847462](https://zenodo.org/records/5847462), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)), simultaneous cuts at two sites on one DNA molecule excise the intervening segment in one physical repair event and erase any earlier scar at the interior site. Across all 133 KP-Tracer tumors (571,092 observed `(cell, intBC)` rows; 567,812 edited), 176,756 edited cassettes (31.1%) carry a physical spanning excision (97,672 `r1–r2`, 69,014 `r2–r3`, and 10,070 `r1–r2–r3`).

Standard character-matrix workflows ([`Cassiopeia 3.0.0`](https://pypi.org/project/cassiopeia-lineage/), [`Startle v1.1.0+`](https://github.com/raphael-group/startle)) flatten each three-target cassette into three independent columns (`r1`, `r2`, `r3`), copying a single spanning deletion across 2 or 3 columns:

1. **Exact Physical Counterexample (`3505_Lkb1_T3`, four real cells across two cassettes):**
   - Flattened six-column star-homoplasy parsimony (`Cassiopeia 3.0.0` and `Startle small --unweighted`) triple-counts one 108-bp `r1–r3` deletion (`CCGAA[113:108D]CGGAG`) on cassette `GCCTTCAATTCCAA`, scoring `((c1,c2),(c3,c4))` at 14 edits vs. `((c1,c3),(c2,c4))` at 17 edits (weighted default `Startle small`: 11.90 vs. 14.39).
   - Under physical cassette mechanics (1 spanning deletion = 1 event; late `r1–r3` deletion erases earlier `r2 = TAACG[163:2D]ATCTC`), **History A `((c1,c3),(c2,c4))`** and **History B `((c1,c2),(c3,c4))`** match all 24 observed target alleles at an exact **12 vs. 12** physical Cas9 event tie (confirmed independently by single-event collapsed `Startle small --unweighted`: 12 vs. 12).
2. **Clade Flips Across 10 Untruncated High-Excision Primary Tumors (2,978 cells; 1,291 unique profiles; 10–28 cassettes):**
   - Masking only the 5,375 duplicate column copies of physical spanning deletions (keeping every cell and every physical edit intact, with `"NC"` masked as missing) flips **419 of 1,142 (36.7%)** deterministic `Cassiopeia 3.0.0` greedy clades (zero repeat-run variance)—including 45 of 132 (34.1%) on `3505_Lkb1_T3` and 41 of 72 (56.9%) on 26-cassette `3703_NT_T2`—and **527 of 1,271 (41.5%)** neighbor-joining clades.
   - Under `Startle v1.1.0+`, weighted empirical-prior defaults shift **817 of 1,271 (64.3%)** clades (flat consensus loses 57 of 190) and `--unweighted` parity shifts **920 of 1,271 (72.4%)** (same-seed NJ 806 of 1,271; consensus loses 64 of 202), compounding 42.4%–81.2% weighted (56.1%–91.1% unweighted) seed-42 vs. seed-7 drift on unchanged flattened matrices.
3. **Physical Cassette Audit ([`phylo.lineage.cassette`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/)) vs. Flattened Scar Intervals ([`phylo.lineage.scar`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/)) & Synthetic Controls:**
   - Across all **109 of 133** KP-Tracer tumors within live single-run bounds (`3–384` unique profiles, `1–48` physical cassettes; 82.0% of the atlas, retaining all 26–28 cassettes on `3703_NT_T1/T2/T3` untruncated), `phylo.lineage.cassette` recovers **1,238** distinct spanning-excision features and **71** unique temporal scar-before-excision overwrite orderings while resolving **0** clades (94 of 109 below the cassette power floor; 15 of 109 clearing it).
   - Across the 10 focal tumors, flattened `phylo.lineage.scar` emits **359** clade intervals with **192** crossing conflicts, all of which drop to **0** physical clades and **0** conflicts under `phylo.lineage.cassette` (which recovers 215 excision features and 18 unique overwrites). Identical-cell contrasts replicate the collapse on complete `3732_Lkb1_T1` (2 empirical-prior intervals and 15 statistical-mode clades `→ 0`), complete `3513_NT_T4` (3 and 7 `→ 0`), and full 316-profile `3513_NT_T4` (53 intervals and 14 conflicts `→ 0`).
   - On **synthetic `16 × 48` controls** carrying 50% `r1–r2` spanning excisions (not tumor data; `generate_synthetic_48cassette_benchmark.py`), `phylo.lineage.cassette` resolves **12 of 12 (100%)** planted full-tree clades (0 gaps, both models; 10/10 subset clades at `12 × 24`) on the positive control and returns **0 of 12** false positives on the matched private-edit null control.

## Quick Verification (Zero External Dependencies, < 1 Second)

```bash
python -B check_competing_histories.py
```

Requires Python 3.9+ standard library only. Loads `results/telling_subclone_example.csv`, replays both physical histories from an intact root, verifies all 24 observed target alleles (12 vs. 12), and checks both flattened (14 vs. 17 vs. 18) and collapsed (12 vs. 12 vs. 13) six-column scores.

## Generate Synthetic `16 × 48` Positive & Null Controls

```bash
python -B generate_synthetic_48cassette_benchmark.py --mode positive > inputs/synthetic_48cassette_positive_control.tsv
python -B generate_synthetic_48cassette_benchmark.py --mode null     > inputs/synthetic_48cassette_null_control.tsv
```

## Repository Layout

| File | Purpose |
|---|---|
| `check_competing_histories.py` | Zero-dependency Python 3 verifier for the exact 4-cell × 2-cassette `3505_Lkb1_T3` tie (12 vs. 12 physical; 14 vs. 17 flattened) |
| `generate_synthetic_48cassette_benchmark.py` | Generator for the synthetic 16-cell × 48-cassette positive and null controls (`50%` `r1–r2` spanning excisions; not tumor data) |
| `results/summary_metrics.csv` | All 10 untruncated focal KP-Tracer tumors: excision rates, `Cassiopeia 3.0.0`, `Startle v1.1.0+`, flattened `phylo.lineage.scar`, and `phylo.lineage.cassette` metrics |
| `results/clade_audit_summary.csv` | Atlas-wide 133-tumor census, 109-tumor live scope, identical-cell flattened vs. physical contrasts (`3732_Lkb1_T1`, `3513_NT_T4`), and synthetic `16 × 48` controls |
| `results/atlas_133_envelope.csv` | Per-tumor scope, cassette counts, spanning excision rates, and `phylo.lineage.cassette` outcomes across all 133 KP-Tracer tumors |
| `results/telling_subclone_example.csv` | Four real cells across two cassettes (`GCCTTCAATTCCAA`, `TTTCGTCGCTCTTC`) from `3505_Lkb1_T3` with verbatim CIGAR strings and UMI/read counts (`CC BY 4.0`, Yang et al. 2022) |
| `results/baseline_versions_and_controls.json` | Exact upstream tool versions (`Cassiopeia 3.0.0`, `Startle v1.1.0+`, `LAML 1.0.5`), 4-cell weighted/unweighted scores, and unchanged-matrix `Startle` seed-drift controls |
| `results/citations_verified.json` | Crossref-verified citation metadata (5/5 DOIs, full author rosters, article numbers) |
| `inputs/` | Sanitized public inputs (`spot_3505_Lkb1_T3_4cell_cassettes.tsv`, synthetic `16 × 48` positive/null TSVs, documented `phylo.lineage.cassette` request template) |
| `figures/` | Publication dark-plate PNGs (`1600 × 900` hero + `1600 × 1600` micro-visual), outlined SVGs, JSON manifests (`audit: []`), `render_figures.py`, and `lixfig.py` |
| `DATA_PROVENANCE.md` | Full upstream citations (all 23 Yang et al. authors, Chu et al. 2025 art. 189), DOIs, Zenodo SHA-256 checksums, and software versions |
| `AGENTS.md`, `SKILL.md` | Machine-readable discovery pointer and step-by-step auditing skill |

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- **Lixiviant Workflows:**
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `Cassiopeia` v3.0.0 (`https://pypi.org/project/cassiopeia-lineage/`, `https://github.com/YosefLab/Cassiopeia`), `Startle` v1.1.0+ (`https://github.com/raphael-group/startle`), `LAML` v1.0.5 (`https://pypi.org/project/laml/`, `https://github.com/raphael-group/LAML`)
- **Primary Dataset & License:** Yang et al. (2022), `GSE191015` / `PRJNA790051` / Zenodo `5847462` (`https://zenodo.org/records/5847462`, GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015`, DOI `https://doi.org/10.1016/j.cell.2022.04.015`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)

## License

Original scripts and summary tables in this folder are released under the **MIT License**. Upstream KP-Tracer allele strings in `results/telling_subclone_example.csv` and `inputs/spot_3505_Lkb1_T3_4cell_cassettes.tsv` are reproduced from Yang et al. (*Cell*, 2022; Zenodo `5847462`) under **[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)**.
