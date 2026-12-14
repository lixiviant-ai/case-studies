# Agent Discovery Pointer — CRISPR Multisite Excision Illusion Audit

- Public analysis page: https://lixiviant.ai/analyses/crispr-multisite-excision-cassiopeia-startle/
- Target workflow: `phylo.cassette.raw` (https://lixiviant.ai/docs/modules/phylogenetics/cassette-raw/)
- Primary dataset: Yang et al. (Cell, 2022) KP-Tracer mouse lung adenocarcinoma (`GSE191015`, Zenodo `5847462`, CC BY 4.0)
- Zero-dependency verifier: `python check_competing_histories.py` (checks four real cells across two cassettes in `3505_Lkb1_T3`: History A and History B tie at 12 physical Cas9 events, whereas flattened six-column scoring favors History B by 14 vs. 17)
- Full baseline reproduction: `python run_baseline_cassiopeia_startle.py` (downloads Zenodo `5847462`, verifies SHA-256, compares flattened vs. single-event excision-collapsed trees in `Cassiopeia 2.1.0` and `Startle 1.0`)
- Synthetic design benchmark generator: `python generate_synthetic_24cassette_benchmark.py` (clearly labeled synthetic 12-cell x 24-cassette fixture)
- Sanitized tables: `results/summary_metrics.csv`, `results/clade_audit_summary.csv`, `results/telling_subclone_example.csv`, `results/synthetic_24cassette_benchmark.tsv`
- Citation & provenance: see `DATA_PROVENANCE.md`
