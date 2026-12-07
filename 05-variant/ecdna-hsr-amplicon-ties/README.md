# Circular ecDNA vs. Chromosomal HSR Amplicon Ties — Companion Verification Package

**Datasets:** `AmpliconRepository.org` GRCh38 breakpoint graphs (`CC BY 4.0`) for `COLO320 DM & HSR hg38` (`6af24d06ae2ff813c362ae2c`, AmpliconArchitect 1.3.r5 / AmpliconClassifier 2.0.1), `CoRAL cell lines` (`6af2505dcc6137830562b20e`, 24 cancer cell lines), and `GBM39` AmpliconArchitect (`6af25db03dbb2718e0630ffa`) (Wu et al. 2019; Hung et al. 2021; Zhu et al. 2024; Luebeck et al. 2026)  
**Lixiviant Workflows:** [`variant.analyze_tumor_cna`](https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/) v1 + [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/) v1 · [Read the article](https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/)

## 10-Second Zero-Dependency Verification (Python 3 Standard Library Only)

Run the standalone verification script directly against the frozen public `AmpliconRepository` files in `inputs/`:

```bash
python3 verify_ecdna_hsr_tie.py
```

This checks four deterministic properties on the dominant high-copy cycle across all four showcase loci (`GBM39EC` 1.257 Mb / 87×, `GBM39HSR` 1.257 Mb / 95×, `COLO320HSR` dominant `Cycle 3` 1.160 Mb / 39×, and `PC3HSR_mono` dominant `Cycle 1` 3.128 Mb / 24×):
1. **Valid competing topologies:** Witness A contains one autonomous circular ecDNA molecule; Witness B contains 0 autonomous circles (a single connected chromosomal tandem HSR walk).
2. **Exact flow conservation:** Flow imbalance equals 0 at every interior segment boundary in both Witness A and Witness B.
3. **Exact short-read parity:** Segment copy-number difference equals 0 and breakpoint junction flow difference equals 0 between Witness A and Witness B.
4. **Long-read span barrier (`L_anchor` vs. `L_monomer`):** Under homologous mapped-host insertion along the longest shared chromosomal anchor (`L_anchor`: 372.5 kb in `COLO320HSR`, 454.2 kb in `GBM39EC`, 525.3 kb in `GBM39HSR`, 569.9 kb in `PC3HSR_mono`), 20 kb HiFi, 50 kb ONT, and 100 kb ultra-long ONT subwalk signatures all have symmetric difference 0, breaking only above `L_anchor`. Under ectopic/unanchored chromosomal integration into repetitive DNA, linear molecules must exceed the full monomer length (`L_monomer`: 1.160–3.128 Mb).

## Key Measured Results (32 Audited Focal Amplicons)

| Cohort Summary (`32` GRCh38 focal amplicons) | Standard `AmpliconClassifier` Call | Lixiviant `variant.analyze_tumor_cna` |
| :--- | :--- | :--- |
| Cyclic `ecDNA`-called amplicons with closed graph cycles (`22` total, incl. `COLO320HSR`, `GBM39HSR`, `PC3HSR_mono`) | Point label `ecDNA` (including all 3 metaphase-FISH HSR sister lines) | **`22 / 22` `HSR_OR_ECDNA_ALIAS`** (both circular ecDNA and 0-circle chromosomal HSR fit identically through 100 kb reads) |
| Non-cyclic chromosomal controls (`9` Linear / Complex-non-cyclic / BFB / FAN + `1` acyclic `PC3HSR` call) | `9` non-ecDNA + `1` `ecDNA` (`PC3HSR_mono_amplicon7`, 0 closed cycles) | **`10 / 10` `EXCLUDED`** (no valid cyclic walk; no wet-lab follow-up needed) |
| Mapped-host anchor barrier (`L_anchor`, `22` aliased amplicons) | Not computed | **`132.3 kb` to `1.32 Mb`** (median **`569.2 kb`**): `0/22` at ≤100 kb; `7/22` at 500 kb; `22/22` at 1.5 Mb |
| Ectopic/unanchored monomer barrier (`L_monomer`, `22` aliased amplicons) | Not computed | **`132.3 kb` to `7.32 Mb`** (median **`1.26 Mb`**): `0/22` at ≤100 kb; `3/22` at 500 kb; `12/22` at 1.5 Mb; `18/22` at 4.0 Mb; `22/22` by FISH or CRISPR-CATCH PFGE |

## Files Included

- `verify_ecdna_hsr_tie.py`: Zero-dependency Python 3 verifier reconstructing Witness A (circular ecDNA) and Witness B (0-circle chromosomal tandem HSR) on all 4 dominant showcase loci directly from `inputs/`.
- `amplicon_audit_benchmark.csv`: Complete 32-amplicon benchmark ledger across `COLO320 DM & HSR hg38` and `CoRAL cell lines`, with `AmpliconClassifier` calls, known cytogenetic/locus status, both exact span barriers (`homologous_anchor_bp` and `dominant_monomer_bp`), Lixiviant verdicts through 100 kb reads, and recommended reflex assays.
- `assay_design_summary.csv`: `variant.design_distinguishing_assay` optimal reflex routing across three clinical lab menus (illustrative relative cost weights 1–10).
- `inputs/`: 16 frozen public `_graph.txt` and `_cycles.txt` files from all three `AmpliconRepository.org` (`CC BY 4.0`, `GRCh38`) projects (`COLO320DM`, `COLO320HSR`, `GBM39` AA, `GBM39EC`, `GBM39HSR`, `PC3DM_mono`, and `PC3HSR_mono`), plus `inputs/MANIFEST_PUBLIC_SOURCES.tsv` with SHA-256 checksums.
- `figures/ecdna-hsr-amplicon-ties-hero.png` & `figures/ecdna-hsr-amplicon-ties-triage.png`: Publication figures (`1600×900` dark plates).
- `DATA_PROVENANCE.md`: Complete accessions, all three upstream project IDs, SRA metadata verification notes, SHA-256 digests, and literature references.
