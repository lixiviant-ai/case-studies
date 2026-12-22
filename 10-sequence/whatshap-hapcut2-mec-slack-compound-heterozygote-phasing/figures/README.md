# Figures: Compound-Heterozygote MEC Slack Audit

Both dark-plate figures are rendered deterministically from the frozen sanitized tables under `../data/` using `render_figures.py` and `lixfig.py` (`strict=True`, `audit == []`).

## Panel-to-Table Mapping

| Figure | Canvas | Panel | Source Table(s) & Columns |
| :--- | :--- | :--- | :--- |
| `mec-slack-compound-het-hero.png` | `1600x900` | **A:** Single-read cuts vs. locked controls | `../data/controls_and_spectrum.csv` (`case_id`, `flip_margin`), `../data/pair_level_audit.csv` (`gene`, `hairs_unit_margin`, `hairs_phred_margin`, `hapcut2_min_end_pq`) |
| `mec-slack-compound-het-hero.png` | `1600x900` | **B:** Switch-error rates across 3 truth strata (Illumina & HiFi 9.44x) | `../data/sanitized_summary.csv` (`arm`, `matrix_mode`, `gene_stratum`, `margin_tier`, `n_scored_t2t`, `n_switch_errors_t2t`) |
| `mec-slack-compound-het-reads.png` | `1600x1600` | **A:** `NACA` 8-fragment read-allele pileup (`chr12:56,717,735-56,718,853`) | `../data/hero_locus_fragments.tsv` (`locus_id` = `NACA_illumina30x_switch_error`), `../data/controls_and_spectrum.csv` (`spectrum_levels`) |
| `mec-slack-compound-het-reads.png` | `1600x1600` | **B:** `KCNH2` 29-fragment single-read bridge behind 6/6 PQ = 100 | `../data/hero_locus_fragments.tsv` (`locus_id` = `KCNH2_illumina30x_pq100_cut`) |
| `mec-slack-compound-het-reads.png` | `1600x1600` | **C:** Targeted phasing-panel costs & DNA/Tm feasibility | `../data/panel_design_summary.csv` (`gene`, `regime`, `outcome`, `minimum_total_cost`, `selected_assays`, `n_excluded_by_dna_tm`) |

## Re-rendering Locally

Set `LIXIVIANT_FONT_DIR` to a folder containing static `Inter` (400, 500, 600) and `Source Serif 4` (400) `.ttf`/`.otf` files, then run:

```bash
python3 -B render_figures.py
```

The script writes deterministic PNG, path-outlined SVG, and JSON manifests (`mec-slack-compound-het-hero.json`, `mec-slack-compound-het-reads.json`) with SHA-256 digests of inputs and outputs.
