# Unaligned Quartet Splits — Companion Data & Verification Kit

Companion repository for **[Same four unaligned yeast genes, 100% vs. 97% bootstrap support for opposite trees](https://lixiviant.ai/analyses/unaligned-quartet-splits/)**.

## Quick Verification (< 0.5 seconds, Python 3 stdlib only)

```bash
python scripts/verify_quartet_aligner_flip.py
```

This script independently verifies from the frozen data files in `data/`:

1. Stripping `-` characters from `hero_ykr045c_clustalw.fa` and `hero_ykr045c_muscle5.fa` reproduces `hero_ykr045c_unaligned.fa` byte-for-byte (and likewise for the reversed control `control_yer046w_*`).
2. *S. uvarum* carries a polyglutamine `CAG` expansion in YKR045C (159 `CAG` occurrences vs. 24 in *S. kudriavzevii* and 17 in *S. mikatae*).
3. Exact complete-case Jukes-Cantor four-point distances and 2+2 informative site patterns flip topology solely between ClustalW 2.1 and MUSCLE v5.3 — in opposite directions on YKR045C (ClustalW true vs. MUSCLE v5.3 false) and YER046W (MUSCLE v5.3 true vs. ClustalW false).
4. The frozen 16-locus Ensembl mammalian coding positive control (`positive_control_mammals_16loci.json`; Human, Chimp, Mouse, Rat; 6,333 bp; minimum pairwise identity 81.8%) carries 607 informative sites for the true `{Human, Chimp} | {Mouse, Rat}` split versus 1 and 1 for the two discordant splits.

## Optional Baseline Re-Run

If you have `clustalw2`, `muscle` (v5.3+), and `iqtree2` installed locally, you can reproduce the alignments and IQ-TREE 2 SH-aLRT / UFBoot runs across JC, HKY+G, and GTR+G:

```bash
python scripts/run_aligner_baseline.py --fasta data/hero_ykr045c_unaligned.fa
python scripts/run_aligner_baseline.py --fasta data/control_yer046w_unaligned.fa
```

## Contents

- `data/hero_ykr045c_unaligned.fa`, `hero_ykr045c_clustalw.fa`, `hero_ykr045c_muscle5.fa` — Frozen 4-taxon DNA sequences and alignments for YGOB v7 pillar `Anc_1.237` (YKR045C).
- `data/control_yer046w_unaligned.fa`, `control_yer046w_clustalw.fa`, `control_yer046w_muscle5.fa` — Reversed-flip control ortholog `Anc_7.212` (YER046W).
- `data/positive_control_mammals_16loci.json` — Frozen 16-locus Ensembl (`CC0`) single-copy mammalian coding ortholog positive control (`Human, Chimp, Mouse, Rat`, 6,333 bp).
- `data/ygob_150_loci_aligner_flip_screen.csv` — Complete 150-locus (600-quartet) ClustalW 2.1 vs. MUSCLE v5.3 quartet flip screen.
- `data/top_flipped_quartets_iqtree_audit.csv` — IQ-TREE 2.4.0 JC and HKY+G 1,000-replicate UFBoot audit across top flipped quartets.
- `data/quartet_workflow_audit_summary.csv` — Summary of Lixiviant `sequence.alignment-uniform-phylogeny.v1`, `phylo.sequence.jc.raw`, and `phylo.sequence.tn93.raw` outcomes.
- `scripts/verify_quartet_aligner_flip.py` — Zero-dependency standalone verifier.
- `scripts/run_aligner_baseline.py` — Reproducible aligner and IQ-TREE 2 runner.
- `DATA_PROVENANCE.md` — Upstream source citations, accession details, and licensing.

## Documentation Links

- Quickstart: https://lixiviant.ai/docs/quickstart/
- Sequence module: https://lixiviant.ai/docs/modules/sequence/
- Alignment-uniform phylogeny workflow: https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/
- Phylogenetics module: https://lixiviant.ai/docs/modules/phylogenetics/
- Jukes-Cantor alignment workflow: https://lixiviant.ai/docs/modules/phylogenetics/sequence-jc-alignment/
- TN93 workflow: https://lixiviant.ai/docs/modules/phylogenetics/sequence-tn93-raw/
