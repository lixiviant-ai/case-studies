# HG002 Callset Equivalence, Phasing & Resolving Assay Design — Companion Kit

**Canonical Analysis:** https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/  
**Sample & Assembly:** NIST GIAB `HG002` (`NA24385`), `GRCh38` (273 Challenging Medically Relevant Genes, `CMRG v1.00`)  
**Live Workflows:** [`variant.compare_callsets`](https://lixiviant.ai/docs/modules/variant/compare-callsets/), [`variant.infer_phase_function`](https://lixiviant.ai/docs/modules/variant/infer-phase-function/), [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/), [`sequence.phase-haplotypes.v1`](https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/), [`sequence.design-phasing-panel.v1`](https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/)

## Under-1-Second Local Verification (Python 3 Standard Library Only)

Run the standalone zero-dependency verifier directly from this folder (no third-party packages required):

```bash
python3 verify_hg002_equivalence.py
```

The script independently checks four empirical claims directly against the bundled `GRCh38` reference slices, cohort CSV tables, and public `T2T-HG002-Q100 v5.0q` / `PacBio HiFi Revio 48×` evidence in `inputs/hg002_showcase_loci.json`:

1. **False row discordance (`PRKCG`, `KMT2C`, `FXN`):** Applies post-normalization `DeepVariant 1.5.0` and `GATK 4.2.5.0` edits directly to `GRCh38`, confirming 0 shared VCF rows yet identical diploid DNA SHA-256 digests matching `T2T-HG002-Q100`.
2. **Strict subsets hidden by binary matching (`PKN3` & `DOK7`) + disjoint negative control:** Verifies unmodified raw VCFs in `PKN3` (`DeepVariant` 1 diploid pair vs. `GATK4` 2 pairs), `WhatsHap`-phased `DeepVariant` (1 pair) vs. unphased `GATK4` (16 pairs, 15 excluded) across 5 coding heterozygotes in `DOK7` (`chr4:3,492,850–3,493,400`), and a disjoint single-SNV negative control.
3. **False row concordance (`GALT`, `ZNF469`, `ECHS1`), symmetric tie control, and resolved `GCSH` component:** Confirms exact short-read phasing ties (0 bridging reads; 0 mismatch penalty for both *cis* and *trans*) on `GALT` (`p.Leu218=` + `p.Asn314Asp`, 46 HiFi reads ⇒ *cis*, Los Angeles `D1`), `ZNF469` (`p.Leu2698Gln` + `p.Arg3442Thr`, 23 HiFi reads ⇒ *trans*), and `ECHS1` (`p.Thr75Ile` + `p.Val11Ala`, 15 HiFi reads ⇒ *cis*); checks a balanced 50/50 two-site tie control (`c_cis = c_trans = 60`, margin 0); and confirms all 3 coding pairs in `GCSH` (`NM_004483.5`, 50 sites / 492 fragments) resolve Q30-locked *cis*.
4. **Full-cohort CSV rollup:** Reconciles all 463 discordant windows (120 mutually discordant = 42 exact equivalent + 7 strict subset + 20 partial overlap + 51 disjoint; 27 of 70 binary `rtg vcfeval` matches hide subsets or overlaps plus 1 partial-record `DEAF1` window; all 394 of 394 disjoint windows scored against `T2T-Q100`: 268 `DeepVariant`, 75 `GATK4`, 51 neither), all 372 of 372 concordant coding pairs across 70 genes (0 capped: 152 locked `>Q30` at 100.0% `T2T-Q100` accuracy, 9 fragile `<=Q30`, 211 unbridged ties splitting 121 *cis* vs. 90 *trans*), and all 7 amplicon designs.

## Companion Files

| File | Description |
| :--- | :--- |
| `verify_hg002_equivalence.py` | Zero-dependency Python 3 deterministic verifier (4 checks across showcase loci, negative controls, `GCSH`, and full-cohort CSVs). |
| `inputs/hg002_showcase_loci.json` | Exact `GRCh38` window sequences, `DeepVariant` / `GATK4` / `T2T-Q100` records, negative controls, `GCSH` (`NM_004483.5`) component summary, HGVS annotations, and `PacBio HiFi` read counts. |
| `callset_window_comparison.csv` | Complete 463-window callset-equivalence table comparing `bcftools norm`, `bcftools isec`, `rtg vcfeval`, Lixiviant `variant.compare_callsets`, and `T2T-HG002-Q100 v5.0q` (394/394 disjoint scored, 0 unenumerated). |
| `cmrg_phasing_audit_summary.csv` | Complete 372-pair phasing-audit table across all 48 connected components (0 capped, including `GCSH`) comparing `WhatsHap 2.8`, Lixiviant `sequence.phase-haplotypes.v1`, and `T2T-HG002-Q100 v5.0q`. |
| `phasing_audit_summary_stats.json` | Machine-readable cohort phasing totals, `GCSH` pair breakdown, and symmetric-tie negative control summary. |
| `amplicon_design_summary.csv` | Multi-block whole-gene gap-bridging designs (`INPP5E`, `ZNF469`, `NACA`, `SOHLH1`) and single-pair designs (`GALT`, `ECHS1`, `KCNV2`) with uniform amplicon-length relative costs and `PacBio HiFi` confirmations. |
| `design_panel_negative_control.json` | Unresolvable negative control confirming a 300-bp-only assay menu on `GALT` returns no resolving design. |
| `figures/hg002-equivalence-phasing-hero.{png,svg,json}` | Figure 1 (`1600×900`): `PRKCG` genomic coordinate tracks (left) vs. `GALT` / `ZNF469` / `ECHS1` single-molecule HiFi phasing (right), plus vector SVG and manifest. |
| `figures/hg002-cmrg-audit-summary.{png,svg,json}` | Figure 2 (`1600×1600`): 273-gene `CMRG` summary across 120 mutually discordant windows (top) and all 372/372 coding pairs (bottom), plus vector SVG and manifest. |
| `figures/make_figures.py` & `figures/lixfig.py` | Reproducible dark-plate figure script reading strictly from the sanitized CSV/JSON tables in this folder. |
| `DATA_PROVENANCE.md` & `sha256_manifest.json` | Source URLs, licenses, exact file sizes, baseline tool versions, and SHA-256 digests for upstream inputs and staged outputs. |
| `AGENTS.md` & `SKILL.md` | Machine-readable guidance for coding agents reproducing or extending this workflow via Lixiviant's API or `@lixiviant/mcp`. |

## Scope Limits

- `HG002` (`NA24385`) is a healthy adult reference donor; coding heterozygotes evaluate short-read phasing identifiability across `CMRG` genes rather than pathogenicity (`GALT` `D1`/`D2` serves as a clinical complex-allele benchmark).
- Zenodo `10428664` compares `DeepVariant 1.5.0` (`PASS`) against unfiltered `GATK 4.2.5.0` (`FILTER=.`), so callset-equivalence proportions use the 120 mutually discordant window denominator.
- Genomic primer/material screening on `GRCh38.p14` via `variant.design_distinguishing_assay` confirms `GALT` is feasible on high-molecular-weight DNA (20× depth) and infeasible on fragmented 300-bp FFPE (0 feasible assays), while fixed ±100 bp flanks around `KCNV2` fail GC/Tm screening (73.2 °C) and require shifted primer placement.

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
