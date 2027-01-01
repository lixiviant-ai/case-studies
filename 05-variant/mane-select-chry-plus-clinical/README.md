# MANE Select v1.5, chrY, and the 19,363-gene check

[Read the canonical Lixiviant analysis](https://lixiviant.ai/analyses/mane-select-chry-plus-clinical/)

In [NCBI and EMBL-EBI MANE Human Release 1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) (GRCh38.p14; RefSeq GCF_000001405.40-RS_2025_08, Ensembl 116; [Morales et al., 2022](https://doi.org/10.1038/s41586-022-04558-8)), all 43 chromosome Y records carry the MANE Select tag on `NC_000024.10`. Across the full 19,437-row summary (19,363 Select plus 74 Plus Clinical across 73 GeneIDs), keeping the first row per GeneID returns all 19,363 GeneIDs once yet swaps 28 transcripts away from MANE Select, and keeping the last row swaps 46. Seven genes pass even an ordered exon-length, CDS-length, outer-span, and protein-length check across 2^7 = 128 indistinguishable summary lists.

Separately, under the filtered coding policy from our [GRCh38 HG002 benchmark](https://lixiviant.ai/analyses/vep-snpeff-phase-dependent-coding-consequences-mnv-compensatory-indels-paralog-hg002/) (19,228 Select transcripts with chrY after 135 disjoint exclusions), dropping chrY while adding Plus Clinical gives 19,259 transcripts: 31 more transcripts, 43 fewer GeneIDs, and 117 changed memberships (43 chrY Select removed, 74 Plus added). This folder compares published GRCh38.p14 reference models and reference proteins only; zero individual genomes, variant calls, VEP/SnpEff runs, clinical interpretations, or hosted API jobs were executed here.

![Two panels separating full MANE v1.5 deduplication from filtered coding policies (GRCh38.p14). Left: across all 19,363 GeneIDs, status filtering yields 0 swaps, while keeping the first row swaps 28 transcripts (13 same outer span, 3 length-matched) and keeping the last swaps 46 (23 same span, 4 length-matched). Right: across four filtered coding policies, Select with chrY (19,228 transcripts, 19,228 GeneIDs) vs. Select plus Plus Clinical without chrY (19,259 transcripts, 19,185 GeneIDs) nets +31 transcripts, -43 GeneIDs, and 117 membership changes (-43 chrY Select, +74 Plus).](figures/mane-selection-hero.png)

## Compare a complete list locally

Run from this directory using Python 3.12 or 3.13 standard library only. Supply a UTF-8 TSV (or `.csv`) containing one row per GeneID with headers `#NCBI_GeneID`, `RefSeq_nuc`, and `Ensembl_nuc` (preserving the hash sign, prefixes, and version suffixes):

| `#NCBI_GeneID` | `RefSeq_nuc` | `Ensembl_nuc` |
| :--- | :--- | :--- |
| `GeneID:6334` | `NM_001330260.2` | `ENST00000627620.5` |

This single-row table illustrates the required schema only; submitting a single row under the default policy reports 19,362 missing GeneIDs. Choose a fresh report filename for every run:

```powershell
python -B compare_select.py my_export.tsv --fetch --report differences.tsv
```

The optional `--fetch` flag downloads the pinned 1.1 MB public summary from NCBI into `cache/` when absent and sends no candidate data. For a fully offline run, omit `--fetch` and place the pinned summary in `cache/` or pass `--summary PATH_TO_GZ`. Existing report files are never overwritten.

| Policy flag | Target set |
| :--- | :--- |
| `--policy select` (default) | All 19,363 MANE Select rows in v1.5 (including noncoding rows and patch or non-standard contigs) |
| `--policy hg002` | Filtered 19,228 coding Select rows with chrY, applying the 135 exclusions in `tables/exclusions.csv` |

| Exit code | Meaning | Recommended action |
| ---: | :--- | :--- |
| 0 | GeneID-to-accession-pair membership matches exactly. | Inspect genome assembly, strand, and exon or CDS intervals if annotations still differ. |
| 1 | Lists differ on one or more GeneIDs. | Open the report file; missing or extra GeneIDs point to policy scope, while paired mismatches pinpoint swapped accessions. |
| 2 | Input or file error prevented comparison. | Check headers, version suffixes, duplicate GeneIDs, source paths, pinned bytes, and whether the report path already exists. |

Console output shows at most five differences, while the report lists every mismatch. `compare_select.py` checks complete one-row-per-gene membership only; it does not inspect exon coordinates, sequence content, or genome assembly. For a targeted panel, filter both tables to the same prespecified gene list before comparing accession pairs; for an all-MANE export with multiple isoforms per gene, retain every status-tagged versioned pair and compare sets in both directions with duplicate detection.

## Verify offline tables and replay from pinned NCBI files (stdlib only)

Run the offline verification suite directly with zero network access and zero third-party packages:

```powershell
python -B check.py
```

To fetch all six pinned NCBI MANE v1.5 archives (43,517,320 bytes compressed), verify compressed bytes against the pinned SHA-256 and MD5 digests in `sources.json` (which matched live NCBI `md5checksums.txt` in a separate audit step), rebuild all 7 core CSV tables into `build/`, and run all five full-manifest demonstrations:

```powershell
python -B replay.py --fetch
python -B check.py --demos
```

`check.py --demos` confirms differing GeneID counts of 0 (`select.tsv`), 28 (`first.tsv`), 46 (`last.tsv`), 7 (`constructed_seven.tsv`), and 0 (`hg002.tsv` under `--policy hg002`), plus 135 differences when comparing `hg002.tsv` against full Select.

For a concrete worked comparison after running `replay.py`, run `compare_select.py` on `build/demo/first.tsv` using a fresh report filename (exit code 1 and 28 differences are expected; inspect `GeneID:6334` to see SCN8A Select `NM_001330260.2` / `ENST00000627620.5` versus first-row `NM_014191.4` / `ENST00000354534.11`):

```powershell
python -B compare_select.py build/demo/first.tsv --report first_differences.tsv
```

You can also test the post-inspection 7-gene challenge (expect exit code 1 and 7 differences):

```powershell
python -B compare_select.py build/demo/constructed_seven.tsv --report seven_differences.tsv
```

### Optional pandas reproduction

Install pandas into the same Python environment after running `replay.py --fetch`, then run the independent order-reversal verification (matching the article snippet that reads `cache/MANE.GRCh38.v1.5.summary.txt.gz`):

```powershell
python -m pip install pandas==2.3.3
python -B pandas_check.py
```

Reversing summary order flips the `drop_duplicates` discrepancies between 28 and 46, while filtering `MANE_status == "MANE Select"` returns 0 differences in either order ([McKinney, 2010](https://doi.org/10.25080/majora-92bf1922-00a); verified on Python 3.13.5 / pandas 2.3.3 and [pandas 3.1.2 documentation](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.drop_duplicates.html)).

## Optional extension: picking the longest Ensembl GTF CDS

What if a pipeline selects the longest coding sequence instead of the first row? Measuring distinct genomic positions in Ensembl GTF `CDS` features (omitting separate `stop_codon` rows) across the 73 multi-row genes, MANE Select is uniquely longest at 37 genes, a Plus Clinical isoform is uniquely longest at 28 genes, and 8 genes tie (the 7 length-matched genes in `tables/seven.csv` plus GATA2). Even under the favorable tie-break where MANE Select wins all 8 ties, longest-CDS selection still disagrees with Select at 28 genes (breaking ties by first or last file order raises disagreements with Select to 31 or 33).

Comparing first-row selection (28 changes) directly against longest-CDS selection (28 changes) produces 33 direct gene-level disagreements across 44 union affected genes (16 first-only, 16 longest-only, 11 both selecting the same alternative, and 1 gene, GNAS, where they select two different Plus isoforms: first row `NM_016592.5` has 735 coding bases, Select `NM_000516.7` has 1,182, and longest `NM_080425.4` has 3,111; 12 GeneIDs overlap). Seventeen of the 28 strictly longer Plus choices omit at least one Select coding position. Across all 74 Select-versus-Plus pairs, 61 have exclusive coding positions on both sides, 11 have a strictly larger Plus superset, 1 has a strictly smaller Plus subset (NF1), and 1 has identical coding positions (GATA2). Reproduce both tables offline with standard-library Python after populating `cache/` (using fresh output paths):

```powershell
python -B check_mane_choices.py --out build/rule_changes.csv --ties-out build/tie_cases.csv
```

## Length-matched swaps, combinatorics, patches, and controls

Each MANE record pairs a RefSeq transcript with its matching Ensembl transcript (see [NCBI's MANE overview](https://www.ncbi.nlm.nih.gov/refseq/MANE/)). Across all 19,363 GeneIDs, 19,290 genes have 1 row, 72 genes have 2 rows, and GNAS (GeneID:2778; data records 1,860 to 1,862, physical lines 1,861 to 1,863 including header: First Plus, Second Select, Third Plus) has 3 rows, giving 3 times 2^72 (14,167,099,448,608,935,641,088) single-row-per-gene mappings. Requiring every gene to match MANE Select on chromosome, strand, outer transcript endpoints, outer CDS bounds, ordered exon lengths, ordered GTF CDS lengths, and protein length leaves 1 choice at 19,356 genes and 2 choices at 7 genes (CACNA1C, SLC39A14, DNM1, GRIA3, NEB, SCN8A, SCN2A), generating 2^7 = 128 summary-matched lists (including Select) with 128 distinct reference protein assignments (a constructed catalog check, not a laboratory error rate).

![Two panels on MANE v1.5 length-matched transcript swaps (GRCh38.p14). Top: SCN8A exon 6 window on chr12 plus strand (51,688,650 to 51,689,200). Select (NM_001330260.2, 51,689,005 to 51,689,096) and Plus Clinical (NM_014191.4, 51,688,758 to 51,688,849) both span 92 bp yet are disjoint (247 bp between starts, 155 bp between intervals), sharing 5,848 of 5,940 CDS bp and differing at 2 of 1,980 amino acids (Select vs. Plus: residue 207 V/I, 212 D/N). Bottom: all 7 length-matched genes giving 128 summary-matched lists (CACNA1C 188 bp/22 aa, SLC39A14 170/20, DNM1 139/15, GRIA3 115/9, NEB 105/28, SCN8A 92/2, SCN2A 92/1) and the GATA2 control.](figures/mane-scn8a-exon6-square.png)

Eight concrete examples bound how chromosome filters, isoform swaps, stop-codon rules, and arithmetic filters behave:

- **SHANK3 (`NM_001372044.2`, patch `NW_015148969.2` / `chr22_KQ759762v2_fix`):** Dropped by an exact chr22 filter because its MANE Select transcript maps to a GRCh38.p14 fix patch (one of 64 `off_list` rows in `tables/exclusions.csv`).
- **SCN8A (`NM_001330260.2` vs. `NM_014191.4`, chr12 plus):** Exon 6 occupies disjoint 92-bp intervals with 247 bases between starts and 155 bases between intervals; 1,980-aa proteins differ at residue 207 (V in Select, I in Plus) and residue 212 (D in Select, N in Plus).
- **SCN2A (`NM_001040142.2` vs. `NM_001371246.1`, chr2 plus):** 2,005-aa proteins differ at residue 209 (D in Select, N in Plus); the remaining 2,004 residues match.
- **GATA2 (`NM_032638.5` vs. `NM_001145661.2`, chr3 minus):** Different outer spans, yet identical 1,440-bp GTF CDS and 480-aa reference proteins (0 differences).
- **NF1 (`NM_001042492.3` vs. `NM_000267.4`, chr17 plus):** Same outer span with 63 Select-only and 0 Plus-only coding bases.
- **FGF14 (`NM_004115.4` vs. `NM_175929.3`, chr13 minus):** 193 Select-only and 208 Plus-only coding bases, illustrating intentional curation in the [NCBI v1.5 release note](https://ncbiinsights.ncbi.nlm.nih.gov/2026/03/10/mane-v1-5/).
- **KRAS (`NM_004985.5` vs. `NM_033360.4`, chr12 minus):** In Ensembl GTF `CDS` features, the longer Plus model has only 3 more total coding bases (567 versus 564), yet omits 114 Select positions and adds 117 others. Under the [GENCODE GTF format description](https://www.gencodegenes.org/pages/data_format.html), GTF stores `stop_codon` separately; in these v1.5 files, taking the set union of GTF `CDS` and `stop_codon` recovers Ensembl and RefSeq GFF3 CDS counts (117 Select-only and 120 Plus-only at KRAS because each stop is exclusive; across 19,437 rows, 19,366 shift +3 bp and 71 shift 0 bp; across 74 pairs, 21 shift +3 per side and 53 stay equal).
- **TMEM247 (`NM_001424184.1`, chr2 plus):** 659-bp genomic CDS fails divisibility by three under this benchmark's arithmetic filter; RefSeq notes that adding one A at the RNA's 3' end completes the stop codon (a documented biological exception, never an invalid gene).

## Shipped files and dark-plate figure reproduction

| File | Description |
| :--- | :--- |
| `tables/policies.csv` | Four filtered coding policy totals (19,228, 19,185, 19,302, and 19,259) with distinct GeneIDs (4 rows) |
| `tables/exclusions.csv` | All 135 disjoint Select exclusions under the HG002 rule (64 `off_list` including SHANK3, 70 `no_CDS`, 1 TMEM247) |
| `tables/membership.csv` | All 117 accession changes comparing 19,228 vs. 19,259 (43 chrY Select removed, 74 Plus added) |
| `tables/substitutions.csv` | All 74 first-row (28) and last-row (46) swaps across 73 genes (GNAS appears in both) |
| `tables/pairs.csv` | Complete 74 Select-vs-Plus comparisons with GTF/GFF3 CDS counts, intervals, and reference proteins |
| `tables/seven.csv` | The 7 length-matched gene pairs (CACNA1C, DNM1, GRIA3, NEB, SCN2A, SCN8A, SLC39A14) |
| `tables/blocks.csv` | 1,308 5'-to-3' exon (660) and CDS (648) coordinates (1-based inclusive) for the 14 transcripts in `seven.csv` |
| `tables/rule_changes.csv` | All 44 genes affected by first-row or longest-CDS selection (33 direct disagreements; generated by `check_mane_choices.py`) |
| `tables/tie_cases.csv` | All 8 longest-CDS tied genes (`seven.csv` plus GATA2) with file-order tie outcomes (generated by `check_mane_choices.py`) |
| `sources.json` | Exact byte sizes, SHA-256 digests, and NCBI MD5 digests for all 6 MANE v1.5 inputs |
| `render_figures.py`, `figures/lixfig.py` | Deterministic dark-plate figure renderer (`LIXIVIANT_FONT_DIR` needed for brand fonts; see `figures/README.md`) |

## Public Lixiviant workflow routing

If your task finishes at checking transcript membership, `compare_select.py` completes it offline with zero API calls. When you move to the separate question of annotating alleles against declared transcript models on eligible research VCFs, review [`variant.annotate`](https://lixiviant.ai/docs/modules/variant/annotate/) (version 1, 5 credits per run), [MCP documentation](https://lixiviant.ai/docs/mcp/), [quote guide](https://lixiviant.ai/docs/quotes/), and [research-only terms](https://lixiviant.ai/terms/). The public contract accepts request JSON, a source VCF, a matching reference (including `human-grch38-p14-primary-v1`), and explicit transcript models via `request.transcripts`, links each output allele back to its original VCF record and ALT in `record_lineage.jsonl.gz`, and flags unresolved coding consequences. Replaying a job still reproduces an unintended transcript choice if membership was not checked first. Zero VCFs, VEP/SnpEff runs, or hosted Lixiviant jobs were executed for this study; keep individual genomes, personal variants, clinical records, and controlled-access material off the hosted service.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/mane-select-chry-plus-clinical/
- **Companion Analyses:**
  - Phase-dependent coding consequences in HG002: https://lixiviant.ai/analyses/vep-snpeff-phase-dependent-coding-consequences-mnv-compensatory-indels-paralog-hg002/
  - Same-hits enrichment background: https://lixiviant.ai/analyses/enrichment-background-same-hits/
- **Lixiviant Workflows:**
  - `variant.annotate`: https://lixiviant.ai/docs/modules/variant/annotate/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Upstream Baseline Software & Standards:** pandas 2.3.3 / docs v3.1.2 (https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.drop_duplicates.html, https://doi.org/10.25080/majora-92bf1922-00a), Ensembl VEP Options (https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html, https://doi.org/10.1186/s13059-016-0974-4), GENCODE GTF Format Description (https://www.gencodegenes.org/pages/data_format.html)
- **Primary Dataset & Attribution:** Morales et al. (2022), joint NCBI and EMBL-EBI MANE Human Release 1.5 (https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/, MANE overview https://www.ncbi.nlm.nih.gov/refseq/MANE/, NCBI Insights release note https://ncbiinsights.ncbi.nlm.nih.gov/2026/03/10/mane-v1-5/, DOI https://doi.org/10.1038/s41586-022-04558-8; credit NCBI and EMBL-EBI and consult NCBI data-use policies at https://www.ncbi.nlm.nih.gov/home/about/policies/)
