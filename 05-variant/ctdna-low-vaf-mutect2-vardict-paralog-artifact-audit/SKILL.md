---
name: ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit
description: Audit sub-1% VAF ctDNA somatic calls against independent Panels of Normals, compute empirical paralog molecule origin intervals, and screen decoy-free PSV-anchored amplicons across DNA fragment ceilings using Lixiviant Variant and Sequence workflows.
---

# Skill: ctDNA Low-VAF Background & Paralog Artifact Audit

Use this workflow when triaging sub-1% VAF somatic variant calls from GATK4 `Mutect2`, `VarDictJava`, or `LoFreq` on liquid biopsy cfDNA panels, investigating depth-persistent false positives, or separating genuine somatic variants from pseudogene cross-mapping in homologous genes such as *PMS2* and *CHEK2*.

## Step 1: Verify the Bundled SEQC2 and HG002 Benchmark Locally

```bash
python3 -B 03_verify_examples.py
```

Confirm exit code 0 across all 8 independent checks covering depth-scaling ratios (5.97× `LoFreq` Bf surge, 10.05× Ef surge), 69 of 69 `VarDictJava -f 0.002` `QUAL` trajectories, 16 exact count audits, real cfDNA *PMS2* `MAPQ` 0 collapse, 5 empirical paralog molecule origin intervals, two-aligner parity (`VarDictJava -f 0.005` and `LoFreq` on HG002), assay length ceilings, and SHA-256 digests.

## Step 2: Audit Low-VAF Calls Against Alignments and an Independent PoN

Submit candidate somatic VCFs, alignment slices, reference FASTA, and an optional independent-laboratory Panel of Normals to [`variant.audit_low_vaf_and_quality`](https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/):

- Flag read-end bias, soft-clip enrichment, strand orientation bias, homopolymer slippage, paralog multi-mapping, and shared cross-lab PoN background before raising `QUAL` cutoffs.
- Inspect `G>T`/`C>A` substitution spectra alongside PoN filtering so batch-private 8-oxoG oxidative bursts are handled with read-orientation modeling (`F1R2`) rather than mistaken for panel-wide background.
- For count-level checks against pooled negative controls, evaluate both equal background rates (1.00×) and a conservative inter-laboratory rate ratio (such as 1.35×) so borderline artifacts like *PIK3CA* `chr3:179,210,250 GA>G` do not slip through.

## Step 3: Bound Paralog Molecule Origin Explicitly

Where aligners drop multi-mapping `XA` tags (as NIST Novoalign does across *PMS2* exon 15) or where short reads sit inside long identical homology spans, compute per-molecule edit distances against both target and paralog decoys and submit them to [`sequence.paralog-molecule-support.v1`](https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/):

- Inspect exact `[min, max]` target-read intervals at excess-edit budget 0 and under realistic homopolymer or sequencing-error excess-edit budgets.
- Separate excluded paralog bleed (*CHEK2* exon 15 [0, 0] at excess-edit budget 0) and slack-sensitive ties (*PMS2* exon 15 widening from [4, 10] to [0, 10] at excess-edit budget 4) from resolved long-read evidence (PacBio HiFi `MAPQ` 60 *CHEK2* intron 13 locked at [14, 14] at excess-edit budget 20).

## Step 4: Screen Decoy-Free PSV-Anchored Assays Under Specimen Fragment Ceilings

Submit unresolved paralog loci and a reference FASTA containing paralog decoys to [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/):

- Screen candidate primers under explicit material ceilings: fragmented cfDNA (<=170 bp), archival FFPE (<=300 bp), and high-molecular-weight DNA (<=5,000 bp).
- Route cfDNA-infeasible paralog loci directly to the shortest decoy-free HMW amplicon (*CHEK2* exon 15 at 2,200 bp; *PMS2* exon 12 at 4,176 bp) or escalate to long-range PCR beyond 5 kb / single-molecule long reads (*PMS2* exon 15) instead of ordering deeper short-read cfDNA runs.

## Scope Caveats

- SEQC2 Sample Bf and Sample Ef are contrived cell-line materials without biological clonal hematopoiesis (CHIP); clinical plasma cfDNA pipelines still require matched PBMC sequencing.
- Because `Mutect2` Sample Ef pure somatic true positives contain 0 indels >=7 bp, alignment-CIGAR forensics cannot validate sensitivity on soft-clip-assembled large indels without local haplotype realignment.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit/
- **Lixiviant Workflows:**
  - `variant.audit_low_vaf_and_quality`: https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** GATK4 Mutect2 4.7.0.0 (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0), VarDictJava 1.8.4 (https://github.com/AstraZeneca-NGS/VarDictJava), LoFreq 2.1.5 (https://github.com/CSB5/lofreq), BWA 0.7.19 (https://github.com/lh3/bwa/releases/tag/v0.7.19), SAMtools 1.25 (https://github.com/samtools/samtools/releases/tag/1.25), BCFtools 1.25 (https://github.com/samtools/bcftools/releases/tag/1.25)
- **Primary Dataset & License:** Deveson et al. (2021) & Gong et al. (2022), FDA SEQC2 SRP296025 (https://www.ncbi.nlm.nih.gov/sra/?term=SRP296025, Figshare https://doi.org/10.6084/m9.figshare.19092086 & https://doi.org/10.6084/m9.figshare.13511829, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); NIST GIAB HG002 GRCh38 CMRG v1.00 (https://doi.org/10.18434/mds2-2475) & T2T-HG002-Q100 v5.0q (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, Open Consented Public)
