# ctDNA Low-VAF Depth Scaling & Paralog Artifact Audit: Companion Kit

**Canonical Analysis:** https://lixiviant.ai/analyses/ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit/  
**Datasets:** FDA SEQC2 SRP296025 (14 Roche AVENIO ROC2 cfDNA runs; Figshare 10.6084/m9.figshare.19092086 and 10.6084/m9.figshare.13511829, CC BY 4.0) and consented NIST GIAB HG002 (NA24385, GRCh38 CMRG v1.00 / T2T-HG002-Q100 v5.0q)  
**Live Workflows:** [`variant.audit_low_vaf_and_quality`](https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/), [`sequence.paralog-molecule-support.v1`](https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/), [`variant.design_distinguishing_assay`](https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/) (catalog: https://lixiviant.ai/workflows; MCP server: https://lixiviant.ai/mcp)

## Under-1-Second Local Verification (Python 3 Standard Library Only)

Run the standalone zero-dependency verification script directly from this folder (no third-party packages or API credentials required):

```bash
python3 -B 03_verify_examples.py
```

The script independently runs all eight verification checks against the sanitized CSV and JSON files in `results/` and confirms every file digest in `sha256_manifest.json`:

1. **Verified citations (`results/citations_verified.json`):** Checks all 25 Crossref and DataCite bibliography records, including the CC BY 4.0 SEQC2 Figshare DOIs (10.6084/m9.figshare.19092086 and 10.6084/m9.figshare.13511829) and NIST CMRG v1.00 DOI (10.18434/mds2-2475).
2. **Pinned baseline versions and 14-run manifest (`results/upstream_versions.json`, `results/arm_a_run_manifest.csv`):** Verifies GATK 4.7.0.0, VarDictJava 1.8.4, LoFreq 2.1.5, BWA 0.7.19, and SAMtools 1.25 alongside SHA-256 digests, deduplicated depth, and median cfDNA fragment sizes (150 to 157 bp) across all 14 SRP296025 runs (4 ST10 Bf, 4 ST10 Ef, 4 ST20 Bf PoN, 2 ST10 EfIS).
3. **SEQC2 depth-scaling and oxidative-burst checks (`results/depth_scaling_summary.csv`, `results/depth_persistent_bf_fps.csv`, `results/arm_a_snv_spectrum.csv`, `results/arm_a_efis_internal_standards.csv`):** Recomputes the 5.97× `LoFreq` Sample Bf surge (7.25 to 18.00 to 43.25 per replicate) and 10.05× Sample Ef surge (5.00 to 17.75 to 50.25 per replicate), confirms 69 of 69 three-tier persistent `VarDictJava -f 0.002` Bf false positives climb in `QUAL` (64 of 69 strictly monotonic), and checks 0.00 of 49 recall for default `VarDictJava -f 0.01` in 0.2% to 0.5% VAF. It also reconciles native `VarDictJava -f 0.002` symbolic `<INV>` calls (320 = 319 + 1 on Bf; 1,191 = 1,190 + 1 on Ef), the 85.2% `G>T`/`C>A` Sample Ef oxidative burst (98.2% among Ef-only recurrent SNVs), and 12 of 12 EfIS internal standards (9.5% to 19.4% VAF).
4. **Alignment forensics and exact count audits (`results/arm_a_audit_forensics_summary.csv`, `results/arm_a_audit_count_summary.csv`):** Recomputes all 16 exact Fisher noncentral hypergeometric and conditional binomial tail tests (*PIK3CA* flips from p = 0.0080 at 1.00× to p = 0.0400 at 1.35×; all 4 Ef positive controls stay at p <= 4.74e-15). It also checks `LoFreq` Bf FP reduction (70.5%), Ef PPV lift (44.8% to 71.6%), `VarDictJava -f 0.002` Bf FP reduction (62.1%, 198 of 319 audited small variants), `Mutect2` 6 of 6 Bf indel downgrade, and 93.8% to 98.8% somatic TP retention.
5. **Real cfDNA *PMS2* collapse and GRCh38 PSV flanks (`results/arm_a_pms2_cfdna_bleed.csv`, `results/arm_b_psv_flanks.json`):** Recomputes exon 11 to 15 `MAPQ` 0 fractions across all 8 native ST10 cfDNA runs (exon 11: 6.4% to 8.0%, median `MAPQ` 60; exon 12: 72.0% to 76.0%, 100% `XA`; exon 14: 19.4% to 22.8%; exon 15: 87.8% to 91.1%, 100% `XA`) and verifies base-by-base GRCh38 identical spans against *PMS2CL* (310 bp in exon 12; 1,093 bp in exon 15) plus 2 fixed chr16 PSVs in 161 bp of *CHEK2* exon 15.
6. **Empirical paralog molecule origin bounds (`results/arm_b_molecule_costs.json`, `results/arm_b_molecule_bounds.csv`):** Runs an independent per-read edit-cost solver directly on real HG002 BWA-MEM and PacBio Revio HiFi read edit distances (*CHEK2* exon 15 [0, 0] and [0, 4] target reads; *PMS2* exon 15 [4, 10] and [0, 10]; `MAPQ` 60 HiFi *CHEK2* intron 13 positive control [14, 14]).
7. **Two-aligner parity and assay length ceilings (`results/arm_b_aligner_parity.csv`, `results/arm_b_gene_fp_summary.csv`, `results/arm_b_paralog_summary.csv`, `results/arm_b_assay_summary.csv`):** Verifies *CHEK2* false-positive enrichment across both NIST Novoalign (57 `VarDictJava -f 0.005`, 30 `LoFreq`) and BWA-MEM (53 `VarDictJava -f 0.005`, 26 `LoFreq`) against unique controls *TP53* and *KRAS* (0 paralog flags), and checks material-ceiling monotonicity across cfDNA (<=170 bp), FFPE (<=300 bp), and HMW DNA (<=5,000 bp).
8. **Manifest integrity (`sha256_manifest.json`):** Confirms every file in this companion folder matches its recorded SHA-256 digest with zero Python bytecode caches.

## Companion Files

| File or Folder | Description |
| :--- | :--- |
| `03_verify_examples.py` | Zero-dependency Python 3 standalone verifier (8 independent checks, under 0.1 s runtime). |
| `01_fetch_public_slices.sh` | Reproducible download script for SEQC2 Figshare BEDs/truth files, 14 SRP296025 SRA runs, and NIST GIAB HG002 HTTP-range BAM/VCF slices. |
| `02_run_baselines.sh` | Reproducible baseline calling pipeline (GATK 4.7.0.0 `Mutect2` + `F1R2` + ST20 PoN, `VarDictJava` 1.8.4, `LoFreq` 2.1.5) across SEQC2 depth tiers and HG002 aligners. |
| `environment.yml` | Conda environment manifest pinning all baseline bioinformatics packages and versions. |
| `results/` | 17 sanitized summary tables and JSON datasets backing every figure, table, and verifier check. |
| `figures/` | Publication dark-plate PNG/SVG/JSON figures (`ctdna-low-vaf-paralog-audit-hero` and `ctdna-low-vaf-pms2-chek2-track`), `render_figures.py`, `lixfig.py`, and `figures/README.md`. |
| `DATA_PROVENANCE.md` & `sha256_manifest.json` | Upstream dataset accessions, licenses, tool versions, and complete SHA-256 digests. |
| `AGENTS.md` & `SKILL.md` | Machine-readable runbooks for coding agents executing or extending these workflows via Lixiviant's API or `@lixiviant/mcp`. |

## Scope Boundaries

- SEQC2 Sample Bf and Sample Ef are contrived cell-line mixtures without biological clonal hematopoiesis (CHIP); clinical plasma cfDNA sequencing still requires matched PBMC sequencing.
- Inside ROC ∩ CTR_hg38, 49 of 177 KnownPositives are germline Sample B alleles and are excluded from somatic recall (leaving 128 pure Sample A diluted somatic targets).
- In Sample Ef, 85.2% (755 of 886) of unique `VarDictJava -f 0.002` KnownNegatives SNVs and 98.2% (160 of 163) of Ef-only >=2/4 recurrent SNVs are `G>T`/`C>A` from a batch-specific 8-oxoG oxidative burst (22.2% flagged with the blind ST20 PoN versus 1.75 per replicate in `Mutect2` with `F1R2`).
- `Mutect2` Sample Ef pure somatic true positives contain 0 indels of 7 bp or longer (94 SNV calls plus 2 single-base deletions), so alignment-CIGAR forensics cannot validate sensitivity on soft-clip-assembled large indels without local haplotype realignment.
- `Mutect2` with the ST20 PoN ran at native depth across all 10 ST10 evaluation runs (4 Bf, 4 Ef, 2 EfIS), whereas 500× and 1,500× tested tumor-only `Mutect2` with `F1R2`, `VarDictJava`, and `LoFreq`. Alignment forensics depends on aligner multi-mapping signals (`bwa-mem` emits `XA` tags and flagged 3 of 3 *PMS2* exon 15 calls, whereas NIST Novoalign omits `XA` tags and passed all 3 while still flagging 4 of 4 *CHEK2* exon 15 calls via soft-clip enrichment).
- *PMS2* exon 15 `chr7:5,973,418 C>G` sits in an unbenchmarked *PMS2*/*PMS2CL* gene-conversion zone (HET2) excluded from CMRG v1.00 and T2T v5.0q (T2T v5.0q calls *PMS2CL* `chr7:6,751,373 G>C 1|0`), and the 4+4 SEQC2 count audits are representative negative and positive controls.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ctdna-low-vaf-mutect2-vardict-paralog-artifact-audit/
- **Lixiviant Platform & Workflows:** https://lixiviant.ai/workflows | https://lixiviant.ai/mcp
  - `variant.audit_low_vaf_and_quality`: https://lixiviant.ai/docs/modules/variant/audit-low-vaf-and-quality/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** GATK4 Mutect2 4.7.0.0 (https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0), VarDictJava 1.8.4 (https://github.com/AstraZeneca-NGS/VarDictJava), LoFreq 2.1.5 (https://github.com/CSB5/lofreq), BWA 0.7.19 (https://github.com/lh3/bwa/releases/tag/v0.7.19), SAMtools 1.25 (https://github.com/samtools/samtools/releases/tag/1.25), BCFtools 1.25 (https://github.com/samtools/bcftools/releases/tag/1.25)
- **Primary Dataset & License:** Deveson et al. (2021) & Gong et al. (2022), FDA SEQC2 SRP296025 (https://www.ncbi.nlm.nih.gov/sra/?term=SRP296025, Figshare https://doi.org/10.6084/m9.figshare.19092086 & https://doi.org/10.6084/m9.figshare.13511829, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); NIST GIAB HG002 GRCh38 CMRG v1.00 (https://doi.org/10.18434/mds2-2475) & T2T-HG002-Q100 v5.0q (https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/, Open Consented Public)
