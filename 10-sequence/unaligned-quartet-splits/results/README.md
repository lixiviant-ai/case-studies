# Sanitized Results Tables — Column Dictionary

Every mark in `figures/unaligned-quartet-splits-hero.png` and `figures/unaligned-quartet-splits-masking.png`, and every reported metric in the canonical analysis, traces directly to the sanitized CSV and JSON files in this directory and `../verifier_inputs/`.

## `iqtree3_and_modern_aligners_baseline.csv` (59 rows)
Per-locus, per-aligner IQ-TREE 3.1.4 baseline runs (`-m MFP`, `-m JC`, `-m HKY+G`, `-m GTR+G`; `1,000` SH-aLRT and `1,000` UFBoot replicates, `--seed 20261220`) across `YKR045C`, `YER046W`, `YGL081W`, the 16-locus Ensembl mammalian positive control, and the 1,200 bp symmetric null control.
- `aln_cols`, `complete_acgt_sites`: total alignment columns and ungapped 4-taxon `A/C/G/T` columns.
- `s0_true_2plus2`, `s1_false_2plus2`, `s2_false_2plus2`: parsimony-informative 2+2 site-pattern counts supporting splits `S0` (true species tree), `S1`, and `S2`.
- `jc_4pt_split`, `jc_4pt_margin`: complete-case Jukes-Cantor four-point split index (`0`, `1`, `2`) and distance margin.
- `requested_model`, `fitted_model`, `iqtree_split_index`, `iqtree_split_label`, `matches_species_tree`, `sh_alrt` (%), `ufboot` (%).

## `top24_flipped_quartets_iqtree3_muscle_vs_mafft.csv` (24 rows)
Modern aligner parity sweep comparing MUSCLE v5.3 against MAFFT v7.526 (`--auto`, 6-species alignments projected to each focal quartet) in IQ-TREE 3.1.4 across the 24 highest-margin flipped quartets from `../verifier_inputs/top_flipped_quartets_iqtree_audit.csv`.
- `iq3_{jc,hky,mfp}_{m5,mafft}_split`, `*_ufb` (%): inferred split index and UFBoot support under `JC`, `HKY+G`, and default `MFP`.
- `m5_vs_mafft_flip_{jc,hky,mfp}`: boolean indicator of topology reversal between MUSCLE v5.3 and MAFFT v7.526 (`10/24` JC, `13/24` HKY+G, `12/24` MFP).

## `alignment_uniform_phylogeny.csv` (54 rows: 51 admitted verified + 3 envelope refusals)
Sanitized outcomes for `sequence.alignment-uniform-phylogeny.v1` across the 16-locus mammalian positive control, 256 bp `gtr_tkf92` synthetic positive control, 33 yeast hero/control runs, 1,200 bp symmetric null, raw multi-locus `Q1` panels (`32`–`150` loci), and 48-locus 6-species partial-occupancy panels.
- `mode`: `gtr_tkf92`, `banded_indel`, or `jc_tkf91`.
- `loci_used`, `loci_total`: loci covering the focal quartet out of total uploaded loci.
- `outcome`, `resolved_splits`: `resolved`, `unresolved`, or `refused`.

## `quartet_masking_bounds.csv` (10 rows: 9 admitted verified + 1 `gap_policy=reject` refusal)
Sanitized outcomes for `sequence.quartet-masking-bounds.v1` across exact `threshold` (`k80`, `equal_input`) and finite-sample `hard_cap` (`skip_gapped_columns` vs. `reject`) analyses.
- `rho_star`, `rho_star_decimal`: exact fractional masking breakdown threshold and decimal fraction (`× 100` for percent).
- `columns_evaluated`, `skipped_gapped_columns`, `surviving_splits`: complete columns evaluated, gapped columns skipped, and surviving quartet split indices (`0`, `1`, `2`, or `none`).

## `phylo_sequence_audit.csv` (61 rows) & `phylo_sequence_audit_tn93_eigenchannel.csv` (6 rows)
Sanitized outcomes for `phylo.sequence.audit` (`gtr`, `tn93`, `jc69`, and `tn93_eigenchannel` modes; default 10% gap budget, `alpha = 0.05`) across 16 gapped yeast alignments, single-quartet zero-indel YGOB coding panels (`Q1`–`Q4`), the 73-locus 6-species zero-indel panel (all 15 quartets), the 16-locus mammalian positive control, and the 1,200 bp symmetric null.
- `total_sites`, `complete_sites`, `gapped_sites`, `unique_site_patterns`, `s0_s1_s2_counts`.
- `gap_overturn_budget`, `gap_budget_tested`: minimum adversarial gapped columns overturning the leading split vs. 10% tested gap budget.
- `model_adequacy`, `max_base_freq_dev`, `titv_ratio`, `backbone_newick`.

## `citations_verified.json` (12 verified references)
Crossref REST API and Europe PMC Core API verification metadata for all 12 cited papers (0 unverified).
