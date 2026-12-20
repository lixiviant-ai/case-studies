# Figures Provenance & Reproduction

Both dark-plate figures are rendered directly from the sanitized CSV tables in the parent folder using `render_figures.py` and `lixfig.py` (`strict=True`, `audit == []`).

## Figures & Source Tables

| Figure | Dimensions | Panels & Source Tables |
| :--- | :--- | :--- |
| `ecdna-hsr-amplicon-ties-hero.png` (`.svg`, `.json`) | `1600×900` | **Panel A:** Topology equivalence schematic anchored to `GBM39HSR` (`amplicon_audit_benchmark.csv`, 1.26 Mb monomer, 525 kb mapped anchor, 95×). **Panel B:** Log-scale mapped-anchor (`homologous_anchor_bp`) and ectopic-monomer (`dominant_monomer_bp`) span barriers for `COLO320HSR`, `GBM39HSR`, `PC3HSR_mono`, and short-monomer positive controls `HCC827_amplicon2` (6.5 kb) and `HCC827_amplicon3` (6.1 kb). |
| `ecdna-hsr-amplicon-ties-triage.png` (`.svg`, `.json`) | `1600×1600` | **Panel A:** Full 103-unique-graph GRCh38 cohort breakdown from `amplicon_audit_benchmark.csv` (`51` strictly acyclic, `11` foldback linear, `7` open-path loops, `12` cyclic non-`ecDNA`, `22` cyclic `ecDNA`). **Panel B:** Cumulative resolution curves from `resolution_curves_summary.csv` (`n = 22` cyclic `ecDNA` bars/diamonds; `n = 34` all-cyclic counts annotated). **Panel C:** Deterministic vs. noisy (`95%` channel, `<=1%` error) reflex routing from `assay_design_summary.csv` and `noisy_assay_design_summary.csv`. |

## Re-Running Locally

Install Matplotlib (3.10+), NumPy, and Pillow, point `LIXIVIANT_FONT_DIR` to static `Inter` and `Source Serif 4` font files (never committed to the repo), and run:

```bash
python3 render_figures.py
```

Running `render_figures.py` regenerates byte-deterministic `.png`, path-outlined `.svg`, and `.json` manifests recording input CSV SHA-256 digests and confirming `audit == []`.
