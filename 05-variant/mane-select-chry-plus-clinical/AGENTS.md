# AGENTS.md: Operational Guide for Automated Agents

This guide directs coding agents and bioinformatics assistants verifying, replaying, and routing questions from the `mane-select-chry-plus-clinical` companion folder without mixing denominators, mischaracterizing MANE Plus Clinical or TMEM247, or submitting restricted human files.

## 1. Hard Scientific and Compliance Guardrails

1. **Answer the chrY question directly and keep policies independent:** In NCBI and EMBL-EBI MANE Human Release 1.5 (GRCh38.p14; RefSeq GCF_000001405.40-RS_2025_08, Ensembl 116), all 43 chromosome Y records are MANE Select on `NC_000024.10` (chrM has 0 rows). Keeping chrY and excluding MANE Plus Clinical are independent choices, and an exact chr22 filter drops patch-mapped Select records such as SHANK3 (`NM_001372044.2` on `NW_015148969.2` / `chr22_KQ759762v2_fix`, one of 64 `off_list` rows in `tables/exclusions.csv`).
2. **Keep the four experiments and denominators strictly separate:**
   - *Complete-release row-order deduplication (19,363 unique GeneIDs):* Filtering `MANE_status` yields 0 swaps, whereas `keep="first"` swaps 28 transcripts (13 same span, 3 length-matched, 28 protein diffs) and `keep="last"` swaps 46 (23 same span, 4 length-matched, 45 protein diffs; GATA2 unchanged). Reversing row order flips 28 and 46 because GNAS places `NM_000516.7` Select between two Plus rows (data records 1,860 to 1,862; physical lines 1,861 to 1,863).
   - *Longest-CDS comparison (`check_mane_choices.py`):* Across 73 multi-row genes (Ensembl GTF `CDS` positions), Select is uniquely longest at 37, Plus at 28, and 8 tie (`seven.csv` plus GATA2). Even giving Select every tie leaves 28 differences from Select and 33 direct disagreements with first-row selection across 44 union genes (17 of 28 strictly longer choices omit Select coding positions).
   - *Filtered coding policies:* Totals are 19,228 (Select with chrY), 19,185 (Select without chrY), 19,302 (Select+Plus with chrY), and 19,259 (Select+Plus without chrY). Comparing 19,228 to 19,259 shifts +31 transcripts, -43 GeneIDs, and 117 accession memberships (-43 chrY Select, +74 Plus).
   - *Post-inspection 7-gene challenge:* CACNA1C, SLC39A14, DNM1, GRIA3, NEB, SCN8A, and SCN2A generate 2^7 = 128 summary-matched lists (including Select) with 128 protein assignments (a constructed catalog check, never an observed laboratory error rate).
3. **Preserve biological controls and precise notation:** Treat TMEM247 (`NM_001424184.1`, 659 bp genomic CDS) as failing the HG002 modulo-3 filter while RefSeq notes adding one A at the RNA's 3' end completes the stop codon (never an invalid gene). Use explicit Select-vs-Plus residue wording rather than `p.` variant shorthand (SCN8A: 247 bases between starts, 155 bases between intervals, residue 207 V in Select / I in Plus, residue 212 D in Select / N in Plus; SCN2A: residue 209 D in Select / N in Plus). Keep GATA2 (identical 1,440-bp GTF CDS and 480-aa protein), NF1 (63 Select-only, 0 Plus-only), FGF14 (193 Select-only, 208 Plus-only), and KRAS (567 vs. 564 GTF CDS bp overall yet 114 Select-only and 117 Plus-only in GTF CDS-only vs. 117 and 120 in GFF3 CDS; reconciled by GTF `CDS` plus `stop_codon` union across all 19,437 v1.5 rows) intact.
4. **Enforce reference-only and membership-only scope:** This companion compares published GRCh38.p14 reference models and reference proteins only; zero variants, HG002 genotypes, clinical outcomes, VEP/SnpEff runs, or hosted Lixiviant jobs were executed. `compare_select.py` checks complete one-row-per-gene membership only (use a fresh report path; exit 0 match, 1 differences, 2 input/file error), not exon geometry or genome assembly.
5. **Enforce research-only upload terms:** Review [Lixiviant Terms](https://lixiviant.ai/terms/) before touching any upload route. Individual genomes, personal genetic variants, clinical records, and controlled-access collections must stay off the hosted service.

## 2. Zero-Login Local Verification Commands

Run these read-only checks inside this directory with Python 3.12+ standard library only (zero API keys):

```powershell
python -B check.py
python -B compare_select.py my_export.tsv --fetch --report differences.tsv
```

Use `--policy hg002` to test against the 19,228-transcript filtered coding set (`tables/exclusions.csv`). To replay all 7 core tables plus the 2 longest-CDS tables from the 6 pinned NCBI MANE v1.5 archives (`sources.json`), run all demos, run the optional pandas check (`python -m pip install pandas==2.3.3` first), and re-render both dark-plate figures:

```powershell
python -B replay.py --fetch
python -B check.py --demos
python -B check_mane_choices.py --out build/rule_changes.csv --ties-out build/tie_cases.csv
python -B pandas_check.py
python -B render_figures.py
```

## 3. Public Lixiviant Workflow Routing

Browse workflow contracts with zero API key via [Lixiviant MCP](https://lixiviant.ai/docs/mcp/) or [Quote Guide](https://lixiviant.ai/docs/quotes/). Obtain a deterministic upfront quote and explicit user confirmation before accepting any paid run on eligible research VCF inputs ([Pricing](https://lixiviant.ai/pricing/)).

| Analytical question | Public workflow ID | Indicative credits | Exact documentation URL |
| :--- | :--- | ---: | :--- |
| Annotate an eligible research VCF against explicit or installed transcript models (`human-grch38-p14-primary-v1`, `request.transcripts`, `record_lineage.jsonl.gz`) | `variant.annotate` | 5 | https://lixiviant.ai/docs/modules/variant/annotate/ |

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/mane-select-chry-plus-clinical/
- **Lixiviant Workflows:**
  - `variant.annotate`: https://lixiviant.ai/docs/modules/variant/annotate/
- **Platform Docs & Terms:** [MCP Guide](https://lixiviant.ai/docs/mcp/), [Quote Guide](https://lixiviant.ai/docs/quotes/), [Pricing](https://lixiviant.ai/pricing/), [Research-Only Terms](https://lixiviant.ai/terms/)
- **Upstream Baseline Software & Standards:** pandas 2.3.3 / docs v3.1.2 (https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.drop_duplicates.html), Ensembl VEP Options (https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html), GENCODE GTF Format Description (https://www.gencodegenes.org/pages/data_format.html)
- **Primary Dataset & Attribution:** Morales et al. (2022), joint NCBI and EMBL-EBI MANE Human Release 1.5 (https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/, MANE overview https://www.ncbi.nlm.nih.gov/refseq/MANE/, DOI https://doi.org/10.1038/s41586-022-04558-8; credit NCBI and EMBL-EBI and consult NCBI data-use policies at https://www.ncbi.nlm.nih.gov/home/about/policies/)
