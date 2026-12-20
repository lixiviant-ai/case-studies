# AGENTS.md — HG002 Callset Equivalence, Phasing & Resolving Assay Design

## Purpose

This companion folder reproduces the 273-gene NIST GIAB `HG002` (`GRCh38`, `CMRG v1.00`) audit comparing `DeepVariant 1.5.0` and `GATK 4.2.5.0` callsets, 30× Illumina coding-pair phasing identifiability, and minimal gap-bridging amplicon design. Coding agents can verify every reported count locally in under one second with zero external dependencies, or run the same decision contracts on new VCFs, read-fragment matrices, and reference FASTAs via Lixiviant's API or `@lixiviant/mcp`.

## Fast Local Verification

```bash
python3 verify_hg002_equivalence.py
```

Expected result: exit code `0` confirming all 4 deterministic checks across `PRKCG`, `KMT2C`, `FXN`, `PKN3`, `DOK7`, `GALT`, `ZNF469`, `ECHS1`, `GCSH` (`NM_004483.5`), negative controls, and all 463 callset windows / 372 coding pairs / 7 amplicon designs.

## Public Lixiviant Workflows

Use only these live workflow identifiers and their documented public contracts:

1. **`variant.compare_callsets`** (`https://lixiviant.ai/docs/modules/variant/compare-callsets/`) — Exact diploid sequence-set equivalence (`exact equivalent`, `strict subset`, `partial overlap`, `disjoint`) from direct VCF + reference FASTA windows (with optional automatic discordant-window discovery) or compact JSON models.
2. **`sequence.phase-haplotypes.v1`** (`https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/`) — Diploid and polyploid read-backed phasing with exact per-pair flip margins, uncollapsed per-molecule read weights (up to 2,048 sites / 25,000 fragments), and unresolved-gap handoffs.
3. **`variant.infer_phase_function`** (`https://lixiviant.ai/docs/modules/variant/infer-phase-function/`) — Direct BAM/CRAM + VCF, fragment, or compact read-matrix phasing with near-optimal phase-family enumeration within a declared Phred budget (e.g., Q30) and assay handoff export.
4. **`sequence.design-phasing-panel.v1`** (`https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/`) — Minimum-cost gap-bridging phasing panel selection that reuses already-locked short-read blocks (`haplotype_window_panel` or `fault_tolerant_phasing`) and flags unresolvable menus explicitly.
5. **`variant.design_distinguishing_assay`** (`https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/`) — Deterministic single-gap assay selection plus direct `GRCh38.p14` primer thermodynamics (SantaLucia 1998 nearest-neighbor Tm), off-target, and sample-material fragment ceiling screening (high-molecular-weight DNA, viable cells, 300-bp FFPE, and 170-bp cfDNA).

## Guardrails for Automated Runs

- Preserve the healthy-donor scope boundary when citing `HG002` coding heterozygotes (phasing identifiability benchmark, not pathogenicity classification).
- Keep the 120 mutually discordant window denominator distinct from the 343 single-caller windows caused by `DeepVariant PASS` vs. unfiltered `GATK4` (`FILTER=.`) in Zenodo `10428664`.
- Re-render figures only from the sanitized CSV/JSON files via `python3 figures/make_figures.py` with `LIXIVIANT_FONT_DIR` pointing to local Inter and Source Serif 4 fonts; never commit local font binaries or preview files.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/
- **Lixiviant Workflows:**
  - `variant.compare_callsets`: https://lixiviant.ai/docs/modules/variant/compare-callsets/
  - `variant.infer_phase_function`: https://lixiviant.ai/docs/modules/variant/infer-phase-function/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
  - `sequence.phase-haplotypes.v1`: https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - `sequence.design-phasing-panel.v1`: https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/
- **Upstream Baseline Tools:** `bcftools` 1.16 run / 1.25 latest (https://github.com/samtools/bcftools/releases/tag/1.25), `RTG Tools` (`rtg vcfeval`) 3.12.1 run / 3.13 latest (https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.13), `hap.py` v0.3.15 (https://github.com/Illumina/hap.py/releases/tag/v0.3.15), `WhatsHap` 2.8 (https://pypi.org/project/whatshap/), `LongPhase` v2.1.2 (https://github.com/twolinin/longphase/releases/tag/v2.1.2), `DeepVariant` 1.5.0 archive / v1.10.0 latest (https://github.com/google/deepvariant/releases/tag/v1.10.0), `GATK` 4.2.5.0 archive / 4.7.0.0 latest (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)
- **Primary Dataset & License:** Behera S. (2023), Zenodo `10.5281/zenodo.10428664` (https://doi.org/10.5281/zenodo.10428664, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/); NIST GIAB `HG002` `GRCh38` `CMRG v1.00` (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/, DOI https://doi.org/10.1038/s41587-021-01158-1) & `T2T-HG002-Q100 v5.0q` (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, `CC0 1.0` https://creativecommons.org/publicdomain/zero/1.0/)
