# Figures: HG002 Phase-Dependent Coding Consequences and Paralog Audit

All figures are rendered directly from the sanitized CSV tables in `../results/` using `lixfig.py` (`plate` theme, `#060607` ground, strict layout and contrast audit `audit == []`, deterministic PNG + path-outlined SVG + JSON manifest exports, and `72 px <= x <= 1527 px`).

## Re-Render Locally

```bash
cd figures
LIXIVIANT_FONT_DIR=/path/to/inter-and-source-serif-4 python3 render_figures.py
```

## Panel-to-Table Provenance

| Figure | Canvas | Panel | Source Table(s) |
| :--- | :--- | :--- | :--- |
| `vep-snpeff-phase-consequences-hero.png` | 1600x900 | Panel A (Phase-dependent coding events) | `../results/mnv_catalog_hg002.csv`, `../results/trans_codon_catalog_hg002.csv`, `../results/compensatory_indels_hg002.csv`, `../results/summary_counts.csv` |
| `vep-snpeff-phase-consequences-hero.png` | 1600x900 | Panel B (Unphased `bcftools csq 1.25` modes) | `../results/summary_counts.csv`, `../results/trans_codon_catalog_hg002.csv`, `../results/mnv_catalog_hg002.csv` |
| `vep-snpeff-codon-indel-paralog-anatomy.png` | 1600x1600 | Panel A (Empirical BAM phasing margins) | `../results/phase_haplotypes_audit.csv` |
| `vep-snpeff-codon-indel-paralog-anatomy.png` | 1600x1600 | Panel B (Paralog molecule origin bounds) | `../results/paralog_origin_support.csv`, `../results/paralog_cmrg_coding_audit.csv` |
| `vep-snpeff-codon-indel-paralog-anatomy.png` | 1600x1600 | Panel C (Distinguishing assay feasibility) | `../results/distinguishing_assays.csv` |

## Accessible Alt-Text

### `vep-snpeff-phase-consequences-hero.png`

Two-panel dark horizontal bar chart of phase-dependent coding consequences on NIST GIAB HG002 across 19,228 MANE Select v1.5 transcripts (4,930 multi-variant). Panel A counts phased same-codon MNV subtypes across full T2T-Q100 v5.0q versus the v5.0q high-confidence BED: 105 altered missense (54 in BED), 103 same-amino-acid (62 in BED), 8 rescued nonsense across 7 transcripts (6 in BED, all 8 of 8 called false stop_gained by VEP 116.3 and SnpEff 5.4c), and 1 rescued synonymous in TTC6 (1 in BED), totaling 217 MNVs across 123 transcripts (123 in 93 BED transcripts; 41 in MUC4 with 0 in BED, 24 in HLA genes with 16 in BED). Panel A also shows 18 true-trans same-codon heterozygote pairs across 11 transcripts (6 in 6 BED transcripts, including the CCHCR1 phantom stop trap) and 7 compensatory indel transcripts (3 in BED, 3 frame-restored). Panel B shows unphased short-read bcftools csq 1.25 outcomes on DeepVariant and GATK4 VCFs. Default mode aborts 100% with exit code 255, and skip-unphased (-p s) leaves 60.2% of DeepVariant (13,635 of 22,663) and 64.0% of GATK4 (15,765 of 24,614) pure-CDS rows unannotated (44.2% and 47.6% on CDS plus or minus 20 bp) while stripping 309 DeepVariant and 358 GATK4 splice-boundary hets. Assume-cis (-p a) drops 0% of pure-CDS rows but fabricates a phantom CCHCR1 p.Arg506* stop, and local mode (-l) drops 0% of pure-CDS rows while reverting to all 8 of 8 false stops; on accurately pre-phased v5.0q truth, bcftools csq -p r drops 0% of pure-CDS rows and rescues 8 of 8 stops and 3 of 3 frame-restoring indel pairs.

### `vep-snpeff-codon-indel-paralog-anatomy.png`

Three-panel dark square figure of empirical BAM read-level phasing, paralog molecule origin bounds, and distinguishing assay feasibility on NIST GIAB HG002. Panel A plots signed unit-weight bridging fragment margins (cis positive right, trans negative left) across 7 loci: SYNE2 (+63 Illumina, +47 HiFi), DNAH11 (+49 Illumina, +49 HiFi), ZC3H3 (+46 Illumina, +29 HiFi), TTC6 (+35 Illumina, +44 HiFi), APOBEC3H (+25 Illumina, +44 HiFi), OR13C2 (272 bp span with 0 unbridged Illumina single-read, +6 Illumina mate-pair, and +55 PacBio HiFi cis bridges), and CCHCR1 (-42 Illumina, -33 HiFi trans bridges, refuting assumed-cis phantom stop fabrication). Panel B plots target-locus supported molecule intervals against the 3-molecule threshold. Unique-locus positive control LRIG2 locks at 62 to 62 of 62 reads at optimal and +50 slack. FCGR2B against GRCh38 reference FCGR2C spans 0 to 10 of 10 (ambiguous) and collapses to 0 to 0 of 10 (excluded) against HG002 homozygous alternate FCGR2C. Shown as dashed ochre intervals, KMT2C against GRCh38 chr21 alone returns 28 to 29 optimal and 8 to 31 at +31 slack because pericentromeric KMT2CP is collapsed in GRCh38 (42 of 42 MAPQ=60 HiFi reads are reference). Panel C maps distinguishing assay feasibility across cfDNA (170 bp cap), FFPE (300 bp cap), and high-molecular-weight DNA. DNAH11 (145 bp) passes all three tiers (1 of 12), OR13C2 (335 bp, 3 of 5) and FCGR2B/FCGR2C (1,965 bp, 6 of 26, 0 off-target) pass high-molecular-weight DNA only, and HYDIN/HYDIN2 fails all three tiers (0 of 40 PSV-anchored candidates avoid HYDIN2 off-target amplification).
