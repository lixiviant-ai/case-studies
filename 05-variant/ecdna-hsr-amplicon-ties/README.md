# Circular ecDNA vs. Chromosomal HSR Amplicon Ties: Companion Verification Package

**Datasets:** [`AmpliconRepository.org`](https://ampliconrepository.org/) breakpoint graphs ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) for `COLO320 DM & HSR hg38` ([`6af24d06ae2ff813c362ae2c`](https://ampliconrepository.org/project/6af24d06ae2ff813c362ae2c) v3, GRCh38, AmpliconArchitect 1.3.r5 / AmpliconClassifier 2.0.1, `PRJNA506071`), `CoRAL cell lines` ([`6af2505dcc6137830562b20e`](https://ampliconrepository.org/project/6af2505dcc6137830562b20e) v2, GRCh38, CoRAL 2.2.0 / AmpliconClassifier 2.0.1, `PRJNA1110283`), and `GBM39` ([`6af25db03dbb2718e0630ffa`](https://ampliconrepository.org/project/6af25db03dbb2718e0630ffa) v4, `hg19`, AmpliconArchitect 1.3.r2 / AmpliconClassifier 2.0.1, `PRJNA338012`)  
**Lixiviant Workflows:** [`variant.analyze_tumor_cna`](https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/) and [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/) · [Read the canonical analysis](https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/)

## 2-Second Zero-Dependency Verification (Python 3 Standard Library Only)

Run the standalone verification script directly against the 24 frozen public `AmpliconRepository.org` (`CC BY 4.0`) files in `inputs/`:

```bash
python3 verify_ecdna_hsr_tie.py
```

The script verifies five deterministic checks with zero external packages and no Lixiviant account required:

1. **Input integrity:** Confirms all 24 frozen `_graph.txt` and `_cycles.txt` files match their SHA-256 digests in `inputs/MANIFEST_PUBLIC_SOURCES.tsv`.
2. **Four dominant GRCh38 showcase ties (`GBM39EC` 1.257 Mb / 87×, `GBM39HSR` 1.257 Mb / 95×, `COLO320HSR` AA Cycle 3 1.160 Mb / 39×, and `PC3HSR_mono` Cycle 1 3.128 Mb / 24×):** Builds **Topology A** (1 autonomous circular ecDNA + chromosomal backbone) and **Topology B** (0 autonomous circles; tandem chromosomal HSR walk spliced along the shared contiguous chromosomal anchor `L_anchor`), verifying zero flow imbalance, zero segment copy-number discrepancy, zero junction flow discrepancy, zero subwalk difference at 150 bp, 20 kb, 50 kb, and 100 kb, and immediate separation immediately above `L_anchor` (372.5 kb to 569.9 kb).
3. **Positive controls:** Confirms short-monomer real-data control `HCC827_amplicon2` (CoRAL Cycle 1, 6,505 bp) ties at 150 bp (diff 0) yet separates cleanly at 20 kb (diff 33), 50 kb (diff 85), and 100 kb (diff 125), and confirms cycle-only `GBM39` `hg19` Cycle 1 (0 open linear paths) returns forced circularity.
4. **Strictly acyclic negative controls:** Confirms `COLO320HSR_amplicon1` (AA Linear) and `BT474_amplicon1` (CoRAL Linear) have zero closed cycles and zero repeated segments, excluding circularity cleanly.
5. **Open-path embedded-loop audit:** Reproduces the 68,205 bp same-orientation self-loop (`3- -> 2- -> 15- -> 14- -> 13- -> 12- -> 3-`) inside `Path 1` of `PC3HSR_mono_amplicon7` (0 explicit closed cycles, labeled `ecDNA` by `AmpliconClassifier` v2.0.1).

## Key Measured Results (103 Unique Classified GRCh38 Amplicon Graphs)

Across all 103 unique classified GRCh38 amplicon graphs (107 classified features across 26 project-sample records spanning 24 distinct cancer cell lines):

| Cohort Stratum / Control | `AmpliconClassifier` v2.0.1 Call | Lixiviant Outcome (`variant.analyze_tumor_cna` + `variant.design_distinguishing_assay`) |
| :--- | :--- | :--- |
| 22 cyclic `ecDNA`-called graphs (incl. FISH HSRs `COLO320HSR` AA, `GBM39HSR` CoRAL, `PC3HSR_mono` CoRAL) | Point label `ecDNA` | 22 / 22 aliased through 100 kb reads (`0/22` resolved <=100 kb; `L_anchor` 132.3 kb–1.32 Mb, median 569.2 kb; `L_monomer` 132.3 kb–7.32 Mb, median 1.26 Mb); 7/22 mapped (3/22 ectopic) at 500 kb; 22/22 mapped (12/22 ectopic) at 1.5 Mb; 22/22 mapped (18/22 ectopic) at 4.0 Mb; 22/22 by FISH or PFGE |
| 12 cyclic non-`ecDNA` graphs (incl. CoRAL `COLO320HSR_amplicon4` reclassified `FAN` + `HCC827` amp2/3) | `BFB`, `FAN`, `Complex-non-cyclic` | 2 / 34 all cyclic graphs (5.9%: `HCC827_amplicon2` 6,505 bp & `HCC827_amplicon3` 6,143 bp) resolve at 20–100 kb; assay design selects 20 kb HiFi (cost 2; noisy 3× cost 6, 0.725% risk) over FISH |
| 69 zero-explicit-cycle graphs (51 strictly acyclic, 11 foldback-only linear, 7 open-path embedded loops) | 68 non-`ecDNA` + 1 `ecDNA` (`PC3HSR_mono_amplicon7`, 0 cycles) | 51 / 51 strictly acyclic cleanly excluded (no follow-up); 11 foldback-only linear and 7 open-path embedded loops (incl. `PC3HSR_mono_amplicon7` 68.2 kb loop) separated explicitly |
| Reflex assay routing (illustrative 1–10 weights, 95% channels at <=1% risk) | Not computed | Viable cells: FISH (5; 3×=15, 0.725%); frozen biopsy (`GBM39HSR`): CRISPR-CATCH PFGE (8; 3×=24, 0.725%); sequencing-only menu: unresolvable (50.0% minimax floor) |

## Scope Limits

- Read-span barriers assume no single read directly bridges an ectopic chromosomal host junction; `AmpliconArchitect` `source` edges connect to endogenous native chromosomes (e.g., `chr8` in `COLO320DM`/`COLO320HSR`), not ectopic integration sites.
- The 26 project-sample records represent 24 distinct cancer cell lines because `COLO320DM` and `COLO320HSR` appear in both the Illumina `AmpliconArchitect` and ONT `CoRAL` cohorts.
- The 51 strictly acyclic exclusions are kept distinct from 11 foldback-only linear graphs and 7 open-path embedded-loop graphs (`PC3HSR_mono_amplicon7`).
- Relative assay weights (1–10) and 95% per-run channel accuracies are illustrative parametric menus; skipping zero-information sequencing runs holds under any positive pricing.

## Files Included

- `verify_ecdna_hsr_tie.py`: Standalone Python 3 stdlib verifier (`<2s`, zero dependencies).
- `amplicon_audit_benchmark.csv`: Full 107-feature / 103-unique-graph GRCh38 benchmark table.
- `resolution_curves_summary.csv`: Exact resolution curves across both `n = 22` cyclic `ecDNA` and `n = 34` all-cyclic denominators.
- `assay_design_summary.csv` & `noisy_assay_design_summary.csv`: Deterministic and noisy (95%, <=1% worst-case error) reflex assay routing tables.
- `orthogonal_evidence_audit.csv`: Native selector orthogonal-evidence integration across four showcase cyclic loci.
- `controls_verification_summary.csv`: Positive and negative control summary ledger.
- `citations_verified.json` & `upstream_tools_verified.json`: Crossref-verified DOIs (11/11) and verified upstream release versions/URLs.
- `inputs/`: 24 frozen public `CC BY 4.0` `*_graph.txt` and `*_cycles.txt` files plus `MANIFEST_PUBLIC_SOURCES.tsv`.
- `figures/`: Reproducible dark-plate figure script (`render_figures.py`), `lixfig.py`, `README.md`, and exported PNG + SVG + JSON manifests (`ecdna-hsr-amplicon-ties-hero.*`, `ecdna-hsr-amplicon-ties-triage.*`).
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`, `sha256_manifest.json`: Agent guidance, reusable audit checklist, provenance, and SHA-256 digests.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `AmpliconClassifier` v2.0.1 (`https://github.com/AmpliconSuite/AmpliconClassifier`), `AmpliconArchitect` v1.6.r2 / archive 1.3.r5 & 1.3.r2 (`https://github.com/AmpliconSuite/AmpliconArchitect`), `AmpliconSuite-pipeline` v1.6.2 (`https://github.com/AmpliconSuite/AmpliconSuite-pipeline`), `CoRAL` v3.1.1 / archive 2.2.0 (`https://github.com/AmpliconSuite/CoRAL`), `Decoil` 2.0.2 (`https://pypi.org/project/decoil/`), `CReSIL` v1.2.0 (`https://github.com/visanuwan/cresil`)
- **Primary Dataset & License:** Turner et al. (*Nature*, 2017, `PRJNA338012`, DOI `https://doi.org/10.1038/nature21356`), Wu et al. (*Nature*, 2019, `PRJNA506071`, DOI `https://doi.org/10.1038/s41586-019-1763-5`), Zhu et al. (*Genome Research*, 2024, `PRJNA1110283`, DOI `https://doi.org/10.1101/gr.279131.124`), Luebeck et al. (*Nature Methods*, 2026, `AmpliconRepository.org` `6af24d06ae2ff813c362ae2c`, `6af2505dcc6137830562b20e`, `6af25db03dbb2718e0630ffa`, DOI `https://doi.org/10.1038/s41592-026-03264-x`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
