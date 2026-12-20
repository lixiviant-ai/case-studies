---
name: crispr-multisite-excision-audit
description: Audit multisite CRISPR-Cas9 lineage-tracing allele tables for spanning deletions, interior scar overwrites, and clade flips before trusting flattened character-matrix trees.
---

# Multisite CRISPR Cassette Excision Audit Skill

Use this workflow when a computational biologist or pipeline analyzes three-target CRISPR-Cas9 lineage-tracing allele tables (`cellBC`, `intBC`, `r1`, `r2`, `r3` such as KP-Tracer) with `Cassiopeia` or `Startle` and needs to separate physical monophyletic clades from artifacts caused by flattening spanning excisions across adjacent matrix columns.

## Step 1 — Quantify Spanning Excision Rates Per `intBC`

Scan raw `(cellBC, intBC, r1, r2, r3)` rows (masking `NONE`, `NA`, `NC`, and blank entries as missing):
- Flag `r1 == r2 == r3` (edited) as three-site spanning excisions (`r1–r2–r3`).
- Flag `r1 == r2` or `r2 == r3` (edited) as two-site spanning excisions.
- Compare per-cassette excision rates before building a character matrix. In Yang et al. (*Cell*, 2022; Zenodo `5847462`), 31.1% of edited cassettes (`176,756/567,812`) across 133 tumors carry spanning deletions; in `3703_NT_T2`, 16 of 26 cassettes carry 0.0% excisions while the overall spanning rate reaches 31.9%.

## Step 2 — Run the Zero-Dependency Physical Tie Verifier

Verify the four-cell, two-cassette `3505_Lkb1_T3` counterexample offline in under 1 second (Python 3.9+ standard library only):

```bash
python -B check_competing_histories.py
```

Confirm that History A `((c1,c3),(c2,c4))` and History B `((c1,c2),(c3,c4))` reproduce all 24 raw target CIGAR strings at an exact `12 vs. 12` physical Cas9 event tie, while flattened six-column scoring awards History B a `14 vs. 17` lead.

## Step 3 — Audit Clade Sensitivity Under Physical Cassette Mechanics

Submit the raw `(cellBC, intBC, r1, r2, r3)` TSV directly to [`phylo.lineage.cassette`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/) (up to 4 MiB, 3–384 unique cell profiles, 1–48 physical cassettes, `cell * cassette <= 18,432`; see `inputs/lixiviant_request_example.json`).

- Evaluate clades under both physical cassette-excision and top-down dropout models at your declared error threshold (e.g., 5%).
- If contrasting against independent-site scar auditing on flattened `3C` columns, submit the flattened table to [`phylo.lineage.scar`](https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) and compare resolved clades and crossing conflicts directly against `phylo.lineage.cassette`.
- Validate positive and null assay-design controls using `generate_synthetic_48cassette_benchmark.py --mode positive` (`12/12` full-tree clades resolved despite 50% spanning excisions) and `--mode null` (`0/12` false positives).

## Step 4 — Report Honest Scope Boundaries

- Never infer independent locus counts from `3C` flattened columns when simultaneous Cas9 cuts couple `r1`, `r2`, and `r3`.
- When running stochastic search baselines such as `Startle`, report unchanged-matrix seed stability alongside encoding-collapse flips, and anchor pure column-duplication sensitivity to deterministic `Cassiopeia 3.0.0` (`cas.solver.greedy` and `cas.solver.nj`).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- **Lixiviant Workflows:**
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `Cassiopeia` v3.0.0 (`https://pypi.org/project/cassiopeia-lineage/`, `https://github.com/YosefLab/Cassiopeia`), `Startle` v1.1.0+ (`https://github.com/raphael-group/startle`), `LAML` v1.0.5 (`https://pypi.org/project/laml/`, `https://github.com/raphael-group/LAML`)
- **Primary Dataset & License:** Yang et al. (2022), `GSE191015` / `PRJNA790051` / Zenodo `5847462` (`https://zenodo.org/records/5847462`, GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015`, DOI `https://doi.org/10.1016/j.cell.2022.04.015`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)
