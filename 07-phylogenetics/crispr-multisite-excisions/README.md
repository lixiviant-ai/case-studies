# Independent-Site Excision Illusions in Multisite CRISPR Lineage Recorders (KP-Tracer Audit)

Companion code and sanitized verification tables for the Lixiviant analysis:
**[One Cas9 Excision, Three "Independent" Columns: How Flattened Cassette Matrices Fabricate Clades in CRISPR Lineage Tracing](https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/)**

## What This Companion Verifies

In three-target CRISPR-Cas9 lineage cassettes (`r1–r2–r3` per `intBC` in Yang et al., *Cell* 2022, KP-Tracer `GSE191015`), simultaneous cuts at two sites on the same DNA molecule excise the intervening segment in one physical repair event, erasing any earlier scar at the interior site. Across all 133 KP-Tracer tumors (571,092 observed `(cell, intBC)` rows; 567,812 edited), 176,756 edited cassettes (31.1%) carry a physical spanning excision (97,672 `r1–r2`, 69,014 `r2–r3`, and 10,070 `r1–r2–r3`).

Standard character-matrix workflows (`Cassiopeia`, `Startle`) flatten each three-target cassette into three independent columns (`r1`, `r2`, `r3`), copying a single spanning deletion across 2 or 3 columns:

1. **Exact Physical Counterexample (`3505_Lkb1_T3`, four real cells across two cassettes):**
   - Flattened six-column star-homoplasy parsimony (`Cassiopeia 2.1.0` and `Startle 1.0 small`) triple-counts one 108-bp `r1–r3` deletion (`CCGAA[113:108D]CGGAG`) on cassette `GCCTTCAATTCCAA`, scoring `((c1,c2),(c3,c4))` at 14 edits vs. `((c1,c3),(c2,c4))` at 17 edits—a 3-edit margin locking `{c1, c2}`.
   - Under physical cassette mechanics (1 spanning deletion = 1 event; late `r1–r3` deletion erases earlier `r2 = TAACG[163:2D]ATCTC`), **History A `((c1,c3),(c2,c4))`** and **History B `((c1,c2),(c3,c4))`** match all 24 observed target alleles at an exact **12 vs. 12** physical Cas9 event tie (confirmed independently by `Startle 1.0 small` on the single-event collapsed matrix: 12 vs. 12).
2. **Clade Flips Across 10 High-Excision Primary Tumors (2,978 cells; 1,297 unique profiles):**
   - Masking only the 5,393 duplicate column copies of physical spanning deletions (keeping every cell and every physical edit intact) flips 45 of 132 (34.1%) `Cassiopeia 2.1.0 VanillaGreedy` clades on `3505_Lkb1_T3`, 40 of 74 (54.1%) on 24-cassette `3703_NT_T2`, and 373 of 1,153 (32.4%) across all 10 tumors (0/132 repeat-run variance).
   - Across `Startle 1.0` and `Cassiopeia 2.1.0`, 56 of 203 (27.6%) flattened consensus clades disappear after single-event excision collapse (11 of 33 on `3505_Lkb1_T3`; 2 of 3 on `3703_NT_T2`).
3. **Physical Cassette Audit (`phylo.cassette.raw`) & Synthetic Recorder-Design Benchmark:**
   - Across the 10 focal tumors, `phylo.cassette.raw` recovers 213 distinct spanning-excision events and 19 temporal scar-before-excision overwrite orderings while certifying 0 clades. Across all 96 KP-Tracer tumors within the single-run size cap (3–224 unique profiles, up to 24 cassettes), 81 of 96 (84.4%) fall below the statistical power floor once `r1–r2–r3` coupling is respected and all 15 clearing it certify 0 clades.
   - Comparing flattened (`phylo.scar.statistical.raw`) and cassette-grouped (`phylo.cassette.raw`) audits on identical cells from `3732_Lkb1_T1` (15 profiles × 10 cassettes) drops 15 supported clades (2 full-tree + 13 subset) to 0 (`3513_NT_T4`: 7 → 0).
   - A clearly labeled **synthetic 24-cassette design benchmark** (`generate_synthetic_24cassette_benchmark.py`, 50% `r1–r2` excisions, zero homoplasy collisions) resolves all 10 subset clades cleanly on `phylo.cassette.raw`.

## Quick Verification (Zero External Dependencies, < 1 Second)

```bash
python check_competing_histories.py
```

Requires Python 3.9+ standard library only. Loads `results/telling_subclone_example.csv`, replays both physical histories from an intact root, verifies all 24 observed target alleles (12 vs. 12), and checks the flattened six-column scores (14 vs. 17 vs. 18).

## Full Baseline Reproduction (`Cassiopeia 2.1.0` & `Startle 1.0`)

```bash
pip install pandas cassiopeia-lineage==2.1.0
python run_baseline_cassiopeia_startle.py --startle-bin /path/to/startle
```

Automatically downloads `KPTracer-Data.tar.gz` from Zenodo record `5847462`, verifies SHA-256 (`45c1f360...7401b` on `KPTracer.alleleTable.FINAL.txt`), prints the 133-tumor excision census, and compares flattened vs. single-event excision-collapsed reconstructions across all 10 focal tumors.

## Repository Layout

| File | Purpose |
|---|---|
| `check_competing_histories.py` | Zero-dependency Python 3 verifier for the exact 4-cell × 2-cassette `3505_Lkb1_T3` tie (12 vs. 12 physical; 14 vs. 17 flattened) |
| `run_baseline_cassiopeia_startle.py` | End-to-end Zenodo `5847462` fetcher (SHA-256 verified) + `Cassiopeia 2.1.0` & `Startle 1.0` flattened vs. collapsed reproduction |
| `generate_synthetic_24cassette_benchmark.py` | Generator for the clearly labeled synthetic 12-cell × 24-cassette recorder-design benchmark (`results/synthetic_24cassette_benchmark.tsv`) |
| `results/summary_metrics.csv` | All 10 high-excision KP-Tracer tumors: excision rates, `Cassiopeia` and `Startle` flips, consensus loss, and `phylo.cassette.raw` summary |
| `results/clade_audit_summary.csv` | Atlas-wide 133-tumor census, 96-tumor breakdown, flattened vs. cassette audits (`3732_Lkb1_T1`, `3513_NT_T4`), and synthetic 24-cassette benchmark |
| `results/telling_subclone_example.csv` | Four real cells across two cassettes (`GCCTTCAATTCCAA`, `TTTCGTCGCTCTTC`) from `3505_Lkb1_T3` with full CIGAR strings and UMI/read counts (`CC BY 4.0`, Yang et al. 2022) |
| `results/synthetic_24cassette_benchmark.tsv` | Pre-generated synthetic 24-cassette recorder-design fixture (clearly labeled synthetic, not biological data) |
| `figures/excision_illusion_2panel.png` | Publication two-panel figure (1600 × 900 px) |
| `DATA_PROVENANCE.md` | Full upstream citations, DOIs, Zenodo checksums, and software versions |
| `AGENTS.md` | Compact machine-readable pointer to public workflow docs and verification scripts |

## License

Original scripts and summary tables in this folder are released under the **MIT License**. Upstream KP-Tracer allele strings in `results/telling_subclone_example.csv` are reproduced from Yang et al. (*Cell*, 2022; Zenodo `5847462`) under **CC BY 4.0**.
