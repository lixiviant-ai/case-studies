# Figure Provenance and Reproduction Guide

Both dark-plate figures are rendered strictly from shipped CSV tables in `../tables/` using `../render_figures.py` and `lixfig.py` (`audit == []`, deterministic PNG/SVG/JSON output, symmetric 72 px margins, and zero hardcoded numeric values).

## 1. Panel-to-Table Lineage

| Figure | Dimensions | Panel | Source CSV files | Columns plotted |
| :--- | :--- | :--- | :--- | :--- |
| `mane-selection-hero.png` | 1600x900 | Panel A (Complete MANE v1.5 deduplication across 19,363 unique GeneIDs: 0 status, 28 first, 46 last) | `../tables/pairs.csv`, `../tables/policies.csv`, `../tables/exclusions.csv` | `keep`, `same_span`, `same_length_profile`, `symbol`, `transcripts` |
| `mane-selection-hero.png` | 1600x900 | Panel B (Separate filtered coding policies: chrY vs. MANE Plus Clinical; 19,228 vs. 19,259 across 117 changes) | `../tables/policies.csv`, `../tables/membership.csv` | `plus_included`, `chrY_included`, `transcripts`, `distinct_gene_ids`, `change` |
| `mane-scn8a-exon6-square.png` | 1600x1600 | Panel A (SCN8A GeneID:6334 exon 6 local genomic window on chr12 plus strand, 51,688,650 to 51,689,200) | `../tables/blocks.csv`, `../tables/seven.csv` | `symbol`, `status`, `feature`, `ordinal_5to3`, `start_1based`, `end_inclusive`, `length_bp`, `select_exons`, `select_spliced_bp`, `select_CDS_bp`, `shared_CDS_bp`, `select_aa`, `aa_mismatches_if_equal_length` |
| `mane-scn8a-exon6-square.png` | 1600x1600 | Panel B (All 7 length-matched genes yielding 128 summary-matched lists, plus GATA2 zero-difference control) | `../tables/seven.csv`, `../tables/pairs.csv` | `symbol`, `keep`, `select_only_bp`, `select_aa`, `aa_mismatches_if_equal_length`, `chrom`, `strand`, `select_CDS_bp`, `plus_only_bp` |

## 2. How to Re-Render

Set `LIXIVIANT_FONT_DIR` to a directory containing the static Inter (Regular, Medium, SemiBold) and Source Serif 4 (Regular) font files, then run from the companion root directory:

```powershell
python -B render_figures.py
```

Running `render_figures.py` verifies font loading, contrast, text collisions, symmetric outer margins (`min_x >= 72.0` and `max_x <= 1527.0`), and x-tick spacing before exporting deterministic `.png`, `.svg`, and `.json` manifests into `figures/`.

## Accessible Alt-Text

### `mane-selection-hero.png`

Two panels separating full MANE v1.5 deduplication from filtered coding policies (GRCh38.p14). Left: across all 19,363 GeneIDs, status filtering yields 0 swaps, while keeping the first row swaps 28 transcripts (13 same outer span, 3 length-matched) and keeping the last swaps 46 (23 same span, 4 length-matched). Right: across four filtered coding policies, Select with chrY (19,228 transcripts, 19,228 GeneIDs) vs. Select plus Plus Clinical without chrY (19,259 transcripts, 19,185 GeneIDs) nets +31 transcripts, -43 GeneIDs, and 117 membership changes (-43 chrY Select, +74 Plus).

### `mane-scn8a-exon6-square.png`

Two panels on MANE v1.5 length-matched transcript swaps (GRCh38.p14). Top: SCN8A exon 6 window on chr12 plus strand (51,688,650 to 51,689,200). Select (NM_001330260.2, 51,689,005 to 51,689,096) and Plus Clinical (NM_014191.4, 51,688,758 to 51,688,849) both span 92 bp yet are disjoint (247 bp between starts, 155 bp between intervals), sharing 5,848 of 5,940 CDS bp and differing at 2 of 1,980 amino acids (Select vs. Plus: residue 207 V/I, 212 D/N). Bottom: all 7 length-matched genes giving 128 summary-matched lists (CACNA1C 188 bp/22 aa, SLC39A14 170/20, DNM1 139/15, GRIA3 115/9, NEB 105/28, SCN8A 92/2, SCN2A 92/1) and the GATA2 control.
