# Publication Figures (`vcf-reference-mismatch-after-conversion`)

Both dark-plate figures are rendered deterministically from `../results/` and `../expected/summary.tsv` by `../render_figures.py` using the bundled `lixfig.py` theme module (zero hardcoded empirical literals, symmetric 72 px canvas margins, empty `audit` list, path-outlined SVG exports, and SHA-256 input manifests).

## Re-running Locally

Install Matplotlib 3.10+, set `LIXIVIANT_FONT_DIR` to a local folder holding static Inter (400, 500, 600) and Source Serif 4 (400) TTF files, and run from the companion root:

```sh
python -B render_figures.py
```

## Panel-to-Table Data Traceability

### 1. `vcf-reference-mismatch-hero.png` (1600x900, Hero)

- **Panel A (Left):** Five-base local sequence tile diagram for `src002` (contig 20, positions 10,000,209 to 10,000,213, sequence ACCAT, substitution C to T) read from `../results/focal_windows.csv`, contrasting shifted position 10,000,210 (producing ATCAT) against original position 10,000,211 (producing ACTAT).
- **Panel B (Right):** Share of literal REF matches and mismatches in `left` (41 matches at 22.0% vs. 145 mismatches at 78.0% of 186 submitted rows) separated above filtered survivors `left_retained` (41 of 41 matching FASTA at 100% vs. 0 of 41 keeping original source position), read from `../expected/summary.tsv` and `../results/variant_validate_summary.csv`.
- **Caption:** Why dropping reference mismatches hides a coordinate shift on 186 chr20 biallelic SNVs from the masked hs37d5 test fixture (deliberate −1 shift). Left: around src002 (C→T at 20:10,000,211), the five-base reference window 20:10,000,209–10,000,213 is ACCAT, placing adjacent C bases at 10,000,210 (shifted −1, yielding ATCAT) and 10,000,211 (original 0, yielding ACTAT); both pass literal REF lookup. Right: shifting all 186 SNVs left produces 145 mismatches (78.0%) and 41 accidental matches (22.0%); discarding the 145 failures removes the only records distinguishing offset 0 from +1, leaving 41 of 41 survivors (100%) matching the FASTA while 0 of 41 (0%) remain at their original positions.

### 2. `vcf-validation-controls-square.png` (1600x1600, Square)

- **Panel A (Top):** Literal REF matches versus source-unchanged positions across all 9 constructed chr20 arms (558 placements of 186 SNVs across `original`, `left`, and `right`; the two-export split in `../extra/` is separate), read from `../expected/summary.tsv` and `../results/variant_validate_summary.csv`, grouping byte-identical positive controls (`original`, `restored`, `alias_mapped` at 186 passing and 186 unchanged), showing `mixed_selected` (186 passing, 109 unchanged, 77 moved), `left` (41 passing, 0 unchanged), `right` (43 passing, 0 unchanged), `left_retained` (41 passing, 0 unchanged, 145 missing), `right_retained` (43 passing, 0 unchanged, 143 missing), and noting `alias_unmapped` (186 rows, unresolved 0/0 evaluable, empty alias list) outside the numeric bars.
- **Panel B (Bottom):** Nearest-match failure categories among REF mismatches in `left` (145 mismatches) and `right` (143 mismatches), read from `../results/mismatch_ambiguity.csv` and `../results/focal_windows.csv`, showing tied flanking REF matches (27/145 at 18.6% including `src015` T-A-T, 28/143 at 19.6%) and observed FASTA equal to submitted ALT (35/145 at 24.1%, 52/143 at 36.4%; overlapping on 7 left and 11 right rows, never summed).
- **Caption:** Reference-check outcomes and nearest-match failure modes across 9 constructed chr20 arms (558 placements of the same 186 biallelic SNVs across original, left, and right on the masked hs37d5 test fixture; the two-export split is separate). Top: literal REF matches (teal) versus source-unchanged positions (blue hatched; hollow coral square for 0). Original, restored, and alias_mapped are byte-identical (186/186 passing and unchanged); reference-guided mixed_selected passes 186/186 while moving 77 positions (41 left, 36 right). Filtered arms left_retained (41/41) and right_retained (43/43) pass REF with 0 unchanged (145 and 143 missing), while alias_unmapped (186 rows, chr20 vs. contig 20, empty alias list) stays unresolved (0/0 evaluable). Bottom: among mismatches (145 left, 143 right), 27/145 (18.6%) and 28/143 (19.6%) have matching REF on both sides (src015 T-A-T), while 35/145 (24.1%) and 52/143 (36.4%) match ALT without any swap (overlaps 7 left, 11 right; do not sum).

## Accessible Alt-Text

### `vcf-reference-mismatch-hero.png`

Two panels on 186 chr20 biallelic SNVs shifted -1 on masked hs37d5. Left: src002 (C->T) in ACCAT (20:10,000,209-10,000,213) has adjacent Cs at 10,000,210 (shifted, ATCAT) and 10,000,211 (original, ACTAT); both pass REF. Right: 145/186 fail (78.0%) and 41 match (22.0%); survivors pass REF 41/41 (100%) but keep 0/41 original POS.

### `vcf-validation-controls-square.png`

Two panels across 9 chr20 arms (558 0/-1/+1 placements of 186 SNVs). Top: original/restored/mapped pass 186/186 unchanged; ref-guided mixed passes 186/186 (77 moved); left/right retained pass 41/41, 43/43 (0 unchanged); unmapped chr20 unresolved (empty aliases). Bottom: ties (27/145, 28/143), FASTA==ALT (35/145, 52/143; overlaps 7, 11).
