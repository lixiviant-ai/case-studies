# Unaligned Quartet Splits — Companion Data & Verification Kit

Companion repository for **[Same Four Unaligned Yeast Sequences: ClustalW, MUSCLE v5, and MAFFT Back All Three Quartet Trees](https://lixiviant.ai/analyses/unaligned-quartet-splits/)**.

![Two-panel dark-plate figure summarizing aligner-driven quartet reversals across YGOB v7 single-copy yeast orthologs evaluated with IQ-TREE 3.1.4 (1,000 ultrafast bootstrap replicates). Left panel: on the same four unaligned DNA sequences of YKR045C (Smik, Skud, Suva, Lklu), ClustalW 2.1 backs the true synteny split S0 ({Smik, Skud} | {Suva, Lklu}) at 78% MFP, 90% HKY+G, 93% GTR+G, and 100% JC; MUSCLE v5.3 backs false split S1 ({Smik, Suva} | {Skud, Lklu}) at 64% MFP, 92% GTR+G, 94% HKY+G, and 97% JC; and MAFFT v7.526 backs false split S2 ({Smik, Lklu} | {Skud, Suva}) at 56% JC, 76% HKY+G, 79% GTR+G, and 82% MFP, while Lixiviant alignment-uniform testing returns zero false splits across all inputs. Right panel: horizontal bar chart of quartet and locus flip rates showing modern MUSCLE v5.3 versus MAFFT v7.526 flips 13 of 24 top quartets (54.2%) under HKY+G, 12 of 24 (50.0%) under default MFP, and 10 of 24 (41.7%) under JC, alongside ClustalW 2.1 versus MUSCLE v5.3 flipping 23 of 24 top quartets (95.8%) under both JC and HKY+G, 81 of 150 loci (54.0%), and 98 of 600 quartets (16.3%).](figures/unaligned-quartet-splits-hero.png)

## Quick Verification (< 0.1 seconds, Python 3 stdlib only)

```bash
python verify_quartet_aligner_flip.py
```

This standalone script requires zero third-party packages and zero Lixiviant API access. From the frozen companion files in `verifier_inputs/` and `results/`, it independently checks:

1. Exact SHA-256 integrity across all staged summary tables, verification inputs, and all nine embedded 4-taxon FASTA records (`verifier_inputs/quartet_sequences_and_alignments.json`).
2. Byte-for-byte gap-erasure identity: stripping `-` from ClustalW 2.1, MUSCLE v5.3, and MAFFT v7.526 (`--auto`) alignments of `YKR045C` (`Anc_1.237`) and `YER046W` (`Anc_7.212`) reproduces the exact unaligned DNA sequences.
3. The polyglutamine `CAG` expansion in *S. uvarum* `YKR045C` (159 `CAG` occurrences vs. 24 in *S. kudriavzevii* and 17 in *S. mikatae*; 450 bp length span).
4. Complete-case Jukes-Cantor four-point distances, 2+2 informative site-pattern balances, and gap counts across all three aligners on `YKR045C` and `YER046W`.
5. Cohort flip denominators: 98 of 600 quartets (16.3%) across 81 of 150 loci (54.0%) in the YGOB v7 screen; 23 of 24 (95.8%) top flipped quartets under both `JC` and `HKY+G` (ClustalW 2.1 vs. MUSCLE v5.3); and modern MUSCLE v5.3 vs. MAFFT v7.526 IQ-TREE 3.1.4 flips (`12/24 = 50.0%` `-m MFP`, `13/24 = 54.2%` `HKY+G`, `10/24 = 41.7%` `JC`).
6. Positive control (`16`-locus Ensembl CC0 mammalian CDS, `6,333 bp`, `81.8%` minimum pairwise identity, `607:1:1` informative sites) and negative null control (`1,200 bp` symmetric quartet, `288/1,200` pairwise differences on all six taxon pairs, `120:120:120` 2+2 sites, JC four-point spread `< 1e-12`).
7. Consistency invariants across all 59 IQ-TREE 3.1.4 baseline rows, 54 alignment-uniform rows, 61 sequence-audit rows, 6 TN93 eigenchannel rows, and 10 masking-bounds rows.

## Optional Baseline Re-Run

If you have `muscle` (v5.3+), `mafft` (v7.526+), and `iqtree3` (v3.1.4+) installed locally (and optionally `clustalw2`), you can reproduce the alignments and IQ-TREE 3.1.4 `-m MFP`, `JC`, `HKY+G`, and `GTR+G` (`-B 1000 -alrt 1000`) runs directly from the frozen unaligned sequences:

```bash
python scripts/run_aligner_baseline.py --record hero_ykr045c_unaligned.fa
python scripts/run_aligner_baseline.py --record control_yer046w_unaligned.fa
```

## Contents

- `verify_quartet_aligner_flip.py` — Standalone zero-dependency Python 3 verifier (`exit 0`, `< 0.1 s`).
- `scripts/run_aligner_baseline.py` — Reproducible aligner and IQ-TREE 3.1.4 runner.
- `verifier_inputs/quartet_sequences_and_alignments.json` — Lossless UTF-8 JSON bundle of the nine frozen 4-taxon DNA FASTAs (`YKR045C`, `YER046W`, and the `1,200 bp` symmetric null) with exact byte SHA-256 digests.
- `verifier_inputs/positive_control_mammals_16loci.json` — Frozen 16-locus Ensembl (`CC0`) single-copy mammalian coding ortholog positive control (`Human, Chimp, Mouse, Rat`, 6,333 bp).
- `verifier_inputs/ygob_150_loci_aligner_flip_screen.csv` — Complete 150-locus (600-quartet) ClustalW 2.1 vs. MUSCLE v5.3 flip screen.
- `verifier_inputs/top_flipped_quartets_iqtree_audit.csv` — Frozen 24-quartet ClustalW 2.1 vs. MUSCLE v5.3 IQ-TREE `JC` and `HKY+G` audit.
- `verifier_inputs/sha256_manifest.json` — SHA-256 manifest for upstream YGOB v7 archive files, embedded FASTA records, and staged tables.
- `results/` — Sanitized IQ-TREE 3.1.4 baseline (`iqtree3_and_modern_aligners_baseline.csv`, `top24_flipped_quartets_iqtree3_muscle_vs_mafft.csv`), Lixiviant workflow summaries (`alignment_uniform_phylogeny.csv`, `quartet_masking_bounds.csv`, `phylo_sequence_audit.csv`, `phylo_sequence_audit_tn93_eigenchannel.csv`), `citations_verified.json`, and column dictionary (`results/README.md`).
- `figures/` — Deterministic `lixfig` renderer (`render_figures.py`, `lixfig.py`), publication PNG + path-outlined SVG + JSON provenance manifests for `unaligned-quartet-splits-hero` (`1600×900`) and `unaligned-quartet-splits-masking` (`1600×1600`), and `figures/README.md`.
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md` — Agent navigation contract, reproducible workflow skill, and upstream source provenance.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/unaligned-quartet-splits/
- **Lixiviant Workflows:**
  - `sequence.alignment-uniform-phylogeny.v1`: https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/
  - `sequence.quartet-masking-bounds.v1`: https://lixiviant.ai/docs/modules/sequence/quartet-masking-bounds/
  - `phylo.sequence.audit`: https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/
- **Upstream Baseline Tools:** `IQ-TREE 3` v3.1.4 (`https://github.com/iqtree/iqtree3/releases/tag/v3.1.4`), `MUSCLE` v5.3 (`https://github.com/rcedgar/muscle/releases/tag/v5.3`), `MAFFT` v7.526 (`https://mafft.cbrc.jp/alignment/software/`), `ClustalW` 2.1 (`http://www.clustal.org/clustal2/`)
- **Primary Dataset & License:** Byrne & Wolfe (2005), `YGOB v7` (`http://ygob.ucd.ie/ygob/data/v7-Aug2012/`, DOI `https://doi.org/10.1101/gr.3672305`, open academic archive `https://ygob.ucd.ie/`); Yates et al. (2026) / Harrison et al. (2024), `Ensembl REST` (`https://rest.ensembl.org/`, DOI `https://doi.org/10.1093/nar/gkaf1239`, `CC0` `https://creativecommons.org/publicdomain/zero/1.0/`)
