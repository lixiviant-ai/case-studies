# AGENTS.md: ctDNA Low-VAF Depth Scaling & Paralog Artifact Audit

## Purpose

This companion folder reproduces the FDA SEQC2 SRP296025 Roche AVENIO cfDNA depth-scaling audit (14 runs; 500×, 1,500×, and native ~4,000×) and the NIST GIAB HG002 GRCh38 *PMS2*/*CHEK2* paralog cross-mapping and resolving assay audit. Coding agents can independently verify every reported number locally in under one second using only the Python 3 standard library, or execute the same public workflow contracts on new somatic callsets, BAM slices, read edit-cost tables, and reference FASTAs via Lixiviant's REST API (https://lixiviant.ai/workflows) or `@lixiviant/mcp` (https://lixiviant.ai/mcp).

## Fast Local Verification

```bash
python3 -B 03_verify_examples.py
```

Expected result: exit code 0 passing all 8 deterministic checks across `results/*.csv`, `results/*.json`, and `sha256_manifest.json` with zero external dependencies and zero bytecode caches.

## Public Lixiviant Workflows

Use only these live workflow identifiers and their documented public contracts:

1. **`variant.audit_low_vaf_and_quality`** (https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/): Audits candidate low-VAF somatic VCF calls directly against BAM/SAM/CRAM alignments, reference homopolymer context, BWA `XA` near-tie paralog tags, and optional independent-laboratory Panel of Normals counts, or runs exact count-level background auditing against control cohorts.
2. **`sequence.paralog-molecule-support.v1`** (https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/): Computes deterministic lower and upper target-read support bounds across homologous target and decoy loci under declared per-molecule edit distances and excess-edit budgets.
3. **`variant.design_distinguishing_assay`** (https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/): Screens candidate amplicon windows directly on GRCh38 against paralog decoy atlases using primer thermodynamics (SantaLucia 1998 nearest-neighbor Tm) and specimen DNA fragment length ceilings (cfDNA <=170 bp, FFPE <=300 bp, HMW DNA <=5,000 bp).

## Guardrails for Automated Runs

- Keep the SEQC2 contrived cell-line scope explicit: Sample Bf and Sample Ef lack biological clonal hematopoiesis (CHIP), so clinical plasma pipelines still require matched PBMC sequencing.
- Exclude the 49 of 177 germline Sample B alleles in ROC ∩ CTR_hg38 so somatic recall uses the 128 pure Sample A diluted targets, and preserve the alignment-CIGAR large-indel caveat (`Mutect2` Sample Ef pure somatic TPs contain 0 indels >=7 bp).
- Report `VarDictJava` low-VAF parity (`-f 0.002` on SEQC2; `-f 0.005` on HG002) alongside default (`-f 0.01`), reconcile symbolic `<INV>` calls (320 = 319 + 1 on Bf; 1,191 = 1,190 + 1 on Ef), and separate batch-specific 8-oxoG `G>T`/`C>A` bursts (85.2% of Ef `VarDictJava -f 0.002` KnownNegatives SNVs) from cross-lab PoN background.
- Preserve the aligner-tag caveat on *PMS2*: `bwa-mem` emits `XA` tags and flags 3 of 3 *PMS2* exon 15 calls, whereas NIST Novoalign omits `XA` tags and passes them; always pair alignment forensics with explicit paralog origin bounds and assay design in segmental duplications.
- Re-render figures strictly from `results/` via `LIXIVIANT_FONT_DIR=/path/to/fonts python3 -B figures/render_figures.py`; never commit local font binaries, `__pycache__`, or temporary files.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit/
- **Lixiviant Platform & Workflows:** https://lixiviant.ai/workflows | https://lixiviant.ai/mcp
  - `variant.audit_low_vaf_and_quality`: https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** GATK4 Mutect2 4.7.0.0 (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0), VarDictJava 1.8.4 (https://github.com/AstraZeneca-NGS/VarDictJava), LoFreq 2.1.5 (https://github.com/CSB5/lofreq), BWA 0.7.19 (https://github.com/lh3/bwa/releases/tag/v0.7.19), SAMtools 1.25 (https://github.com/samtools/samtools/releases/tag/1.25), BCFtools 1.25 (https://github.com/samtools/bcftools/releases/tag/1.25)
- **Primary Dataset & License:** Deveson et al. (2021) & Gong et al. (2022), FDA SEQC2 SRP296025 (https://www.ncbi.nlm.nih.gov/sra/?term=SRP296025, Figshare https://doi.org/10.6084/m9.figshare.19092086 & https://doi.org/10.6084/m9.figshare.13511829, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); NIST GIAB HG002 GRCh38 CMRG v1.00 (https://doi.org/10.18434/mds2-2475) & T2T-HG002-Q100 v5.0q (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, Open Consented Public)
