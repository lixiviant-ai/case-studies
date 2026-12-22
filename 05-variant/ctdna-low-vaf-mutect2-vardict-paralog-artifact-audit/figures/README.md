# Figure Provenance & Re-Rendering Guide

Both publication figures in this folder are rendered deterministically from the sanitized tables under `../results/` using `render_figures.py` and the Lixiviant dark-plate theme (`lixfig.py`).

## How to Re-Render Locally

Set `LIXIVIANT_FONT_DIR` to a local folder containing static Inter (400, 500, 600) and Source Serif 4 (400) fonts (font binaries are not committed to this repository) and run:

```bash
LIXIVIANT_FONT_DIR=/path/to/fonts python3 -B render_figures.py
```

Both renders enforce `strict=True` (`audit == []`) and emit matching `.png`, path-outlined `.svg`, and `.json` manifest files with SHA-256 input digests.

## Panel-to-Table Mapping

### `ctdna-low-vaf-paralog-audit-hero.png` (1600x900)

- **Panel A (0%-tumor Sample Bf false positives per replicate across depth tiers + blind ST20 PoN audit):**
  - `../results/depth_scaling_summary.csv`: columns `caller`, `depth_tier`, `bf_kn_fp_rep1` through `bf_kn_fp_rep4`, `bf_kn_fp_mean`, `ef_somatic_tp_all128_mean`, `ef_kn_fp_mean`.
  - `../results/arm_a_audit_forensics_summary.csv`: columns `evaluation_set`, `baseline_caller`, `audit_mode`, `total_baseline_pass_calls`, `mean_baseline_pass_per_rep`, `retained_calls`, `mean_retained_per_rep` (`VarDictJava -f 0.002` audited small-variant mean 79.75 to 30.25 per replicate).
- **Panel B (*PMS2* exons 11 to 15 `MAPQ` 0 fraction in real SEQC2 cfDNA libraries):**
  - `../results/arm_a_pms2_cfdna_bleed.csv`: columns `sample_group`, `pms2_exon`, `total_reads`, `mq0_reads`, `xa_tagged_pct`, `median_mapq` across all 8 native ST10 runs (4 Sample Bf, 4 Sample Ef; exon 14 exact range 19.4% to 22.8%).
  - `../results/arm_b_psv_flanks.json`: keys `PMS2_ex12_mid`, `PMS2_ex13_mid`, `PMS2_ex14_mid`, `PMS2_ex15_5973418` (`identical_span_bp`).

### `ctdna-low-vaf-pms2-chek2-track.png` (1600x1600)

- **Panel A (`VarDictJava -f 0.002` `QUAL` trajectories on persistent 3-tier Sample Bf false positives):**
  - `../results/depth_persistent_bf_fps.csv`: `caller = VarDictJava_1.8.4_0.002`, `persistence_class = all_3_tiers`, columns `mean_score_500x`, `mean_score_1500x`, `mean_score_native` (n = 69; highlighted site *TYK2* `chr19:10,492,050 C>A`).
- **Panel B (Two-aligner HG002 `PASS` false positives inside the T2T v5.0q benchmark BED):**
  - `../results/arm_b_aligner_parity.csv`: columns `aligner`, `caller`, `gene`, `pass_fps_all_v5bed` (`VarDictJava -f 0.005` and `LoFreq 2.1.5`).
  - `../results/arm_b_gene_fp_summary.csv`: columns `gene`, `lixiviant_bwamem_paralog_flags_in_gene`.
- **Panel C (Empirical paralog target-read origin intervals on HG002 GRCh38 reads):**
  - `../results/arm_b_molecule_bounds.csv`: columns `case_id`, `molecules_evaluated`, `mismatch_budget`, `min_target_molecules`, `max_target_molecules`, `outcome`.
- **Panel D (Decoy-free PSV-anchored amplicon feasibility across DNA material ceilings):**
  - `../results/arm_b_assay_summary.csv`: columns `locus_id`, `feasible_candidates`, `best_amplicon_bp`, `outcome`.

## Accessible Alt-Text

### `ctdna-low-vaf-paralog-audit-hero.png`

Two-panel dark-plate figure from FDA SEQC2 SRP296025 Roche AVENIO cfDNA libraries (150 to 157 bp, 4 ST10 replicates per arm). Panel A tracks 0%-tumor Sample Bf false positives per replicate across 47,127 bp of KnownNegatives from 500x to 1,500x to native (~4,000x) depth and after blind independent-lab ST20 Panel of Normals auditing: LoFreq 2.1.5 (coral circles, all 4 replicates shown per tier) climbs 5.97x from 7.25 to 18.00 to 43.25 per replicate before dropping 70.5% to 12.75 (51 of 173 calls; cream diamond) while lifting Sample Ef PPV from 44.8% to 71.6% at 94.5% somatic TP retention; GATK4 Mutect2 with F1R2 (teal triangles) climbs from 0.00 to 0.75 to 1.50 per replicate and drops to 0.00 (0 of 6 indels retained); a note records VarDictJava -f 0.002 dropping 62.1% from 79.75 to 30.25 per replicate (198 of 319 audited small variants flagged or downgraded). Panel B shows real cfDNA MAPQ=0 percentages across PMS2 exons 11 to 15 for all 8 ST10 libraries (4 Bf blue circles, 4 Ef open teal diamonds): exon 11 anchors at 6.4% to 8.0% MAPQ=0 (median MAPQ 60), exons 13 and 14 sit at 14.7% to 18.6% (194 bp identical span) and 19.4% to 22.8% (290 bp identical span), while exons 12 and 15 collapse to 72.0% to 76.0% (310 bp unbroken identity to PMS2CL) and 87.8% to 91.1% (1,093 bp unbroken identity), both with 100% XA paralog tags and median MAPQ 0.

### `ctdna-low-vaf-pms2-chek2-track.png`

Four-panel square dark-plate figure across SEQC2 Sample Bf and NIST GIAB HG002 GRCh38. Panel A plots all 69 3-tier persistent VarDictJava -f 0.002 Sample Bf 0%-tumor false positives (grey lines) from 500x to 1,500x to native depth: all 69 of 69 climb in QUAL (64 of 69 strictly monotonic), with median QUAL rising from 36 to 71 to 106 (cream circles) and TYK2 chr19:10,492,050 C>A rising from 46.5 to 102.67 to 142.25 (coral dashed triangles). Panel B compares HG002 PASS false positives inside the T2T v5.0q benchmark BED across two aligners: CHEK2 carries 57 Novoalign and 53 BWA-MEM VarDictJava (-f 0.005) FPs (coral circles) plus 30 Novoalign and 26 BWA-MEM LoFreq FPs (blue squares), versus 4 to 6 in TP53 and 2 to 8 in KRAS; BWA-MEM paralog auditing flags 46 sites in CHEK2, 59 in PMS2, and 0 in TP53 and KRAS. Panel C shows five empirical sequence.paralog-molecule-support.v1 target-read origin intervals against a 3-target-read threshold: CHEK2 exon 15 sits at 0 to 0 of 5 target reads at excess-edit budget 0 (coral X, excluded) and 0 to 4 of 5 at excess-edit budget 10 (cream diamond interval, ambiguous); PMS2 exon 15 widens from 4 to 10 of 10 target reads at excess-edit budget 0 (teal circles) to 0 to 10 at 1-bp homopolymer slack excess-edit budget 4 (ambiguous); and the PacBio Revio HiFi MAPQ=60 CHEK2 intron 13 positive control locks at 14 to 14 of 14 target reads even at excess-edit budget 20 (teal circle). Panel D shows a 4-by-3 variant.design_distinguishing_assay feasibility matrix against a 2.375 Mb paralog decoy atlas: TP53 exon 7 resolves at 155 bp across cfDNA (<=170 bp), FFPE (<=300 bp), and HMW DNA (<=5,000 bp); CHEK2 exon 15 (2,200 bp, 1 feasible) and PMS2 exon 12 (4,176 bp, 2 feasible) have 0 feasible assays in cfDNA and FFPE (hatched cells) and resolve only in HMW DNA; and PMS2 exon 15 has 0 feasible assays at <=5,000 bp, requiring >5 kb or long-read HiFi.
