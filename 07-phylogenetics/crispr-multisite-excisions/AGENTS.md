# Agent Discovery Pointer — CRISPR Multisite Excision Illusion Audit

- **Public analysis page:** https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- **Companion repository:** https://github.com/lixiviant-ai/case-studies/tree/main/07-phylogenetics/crispr-multisite-excisions
- **Public Lixiviant workflows:**
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/ (physical multi-site Cas9 cassette-excision and top-down dropout audit; 3–384 cells, 1–48 cassettes, `cell * cassette <= 18,432`, raw TSV up to 4 MiB)
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/ (flattened independent-site empirical-prior scar clade-interval audit; 3–1,024 cells)
- **Primary dataset:** Yang et al. (*Cell*, 2022) KP-Tracer mouse lung adenocarcinoma (`GSE191015`, `PRJNA790051`, Zenodo `5847462`, CC BY 4.0)
- **Zero-dependency verifier (< 1 s):** `python -B check_competing_histories.py` (verifies four real cells across two cassettes in `3505_Lkb1_T3`: History A and History B tie at 12 vs. 12 physical Cas9 events, whereas flattened six-column scoring favors History B by 14 vs. 17)
- **Synthetic control generator:** `python -B generate_synthetic_48cassette_benchmark.py --mode positive|null` (synthetic `16 × 48` cassette positive control resolving `12/12` full-tree clades and matched null control returning `0/12`; not tumor data)
- **Sanitized tables:** `results/summary_metrics.csv`, `results/clade_audit_summary.csv`, `results/atlas_133_envelope.csv`, `results/telling_subclone_example.csv`, `results/baseline_versions_and_controls.json`, `results/citations_verified.json`
- **Sanitized inputs & figures:** `inputs/` (4-cell `3505_Lkb1_T3` cassette TSV, synthetic `16 × 48` positive/null TSVs, request template) and `figures/` (`render_figures.py`, dark-plate PNG/SVG/JSON manifests)
- **Citation & provenance:** see `DATA_PROVENANCE.md`

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- **Lixiviant Workflows:**
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `Cassiopeia` v3.0.0 (`https://pypi.org/project/cassiopeia-lineage/`, `https://github.com/YosefLab/Cassiopeia`), `Startle` v1.1.0+ (`https://github.com/raphael-group/startle`), `LAML` v1.0.5 (`https://pypi.org/project/laml/`, `https://github.com/raphael-group/LAML`)
- **Primary Dataset & License:** Yang et al. (2022), `GSE191015` / `PRJNA790051` / Zenodo `5847462` (`https://zenodo.org/records/5847462`, GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015`, DOI `https://doi.org/10.1016/j.cell.2022.04.015`, `CC BY 4.0` `https://creativecommons.org/licenses/by/4.0/`)
