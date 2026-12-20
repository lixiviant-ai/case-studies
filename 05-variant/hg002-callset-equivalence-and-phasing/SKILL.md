---
name: hg002-callset-equivalence-and-phasing
description: Verify diploid callset equivalence, audit short-read cis/trans phasing margins, and select minimal gap-bridging amplicons using Lixiviant Variant and Sequence workflows.
---

# Skill: HG002 Callset Equivalence, Phasing & Resolving Assay Design

Use this workflow when comparing two short-read variant callsets in complex or tandem-repeat genes, auditing whether concordant 0/1 coding heterozygotes have sufficient read-backed phasing support, or choosing minimal follow-up amplicons to bridge unphased coding blocks.

## Step 1: Verify the Bundled HG002 Benchmark Locally

```bash
python3 verify_hg002_equivalence.py
```

Confirm exit code `0` and exact agreement across all 4 checks (`PRKCG`/`KMT2C`/`FXN` exact equivalence, `PKN3`/`DOK7` strict subsets, `GALT`/`ZNF469`/`ECHS1` ties + `GCSH` resolution, and the 463-window / 372-pair / 7-design CSV rollups).

## Step 2: Classify Discordant Callset Windows

Submit two normalized or raw VCFs plus the reference FASTA (or compact window JSON) to [`variant.compare_callsets`](https://lixiviant.ai/docs/modules/variant/compare-callsets/):

- Separate **exact diploid equivalents** (false row discordance such as `PRKCG`, `KMT2C`, `FXN`) from **strict subsets** (`PKN3`, phased vs. unphased `DOK7`), **partial overlaps**, and true **disjoint** sequence conflicts.
- Report mutually discordant window counts separately from single-caller filter-asymmetry windows (`PASS` vs. `FILTER=.`).

## Step 3: Audit Short-Read Phasing Identifiability & Q30 Margins

Submit per-molecule uncollapsed read matrices across coding heterozygote components to [`sequence.phase-haplotypes.v1`](https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/) and cross-check near-optimal phase families within a Q30 mismatch budget using [`variant.infer_phase_function`](https://lixiviant.ai/docs/modules/variant/infer-phase-function/):

- Separate **phase-locked (`>Q30`)** pairs from **fragile (`<=Q30`)** bridges and **unbridged exact ties** (`margin = 0`).
- Never silently downsample dense components (such as `GCSH` `NM_004483.5` with 50 sites and 492 fragments).

## Step 4: Design Minimal Gap-Bridging Amplicons & Screen Primers

Pass already-locked short-read sub-blocks and candidate amplicon menus to [`sequence.design-phasing-panel.v1`](https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/) to phase multi-block genes with the minimum-cost set of gap-bridging amplicons. Then screen primer thermodynamics and specimen DNA fragment ceilings (high-molecular-weight DNA vs. fragmented 300-bp FFPE) directly against `GRCh38.p14` via [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/) before ordering oligos.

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
