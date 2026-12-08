# Sequence case studies

Where do the reads support more than one alignment or phase?

- [Same four unaligned yeast genes, 100% vs. 97% bootstrap support for opposite trees](unaligned-quartet-splits/): Across 150 indel-rich single-copy yeast orthologs from YGOB v7 (600 quartets), `ClustalW 2.1` and `MUSCLE v5.3` flip at least one quartet split on 81 of 150 loci (54.0%; 98/600 quartets) — including `YKR045C` at 100% vs. 97% UFBoot and the reversed `YER046W` control at 95% vs. 75%. Lixiviant's alignment-uniform audit (`sequence.alignment-uniform-phylogeny.v1`) abstains identically across raw DNA, ClustalW, and MUSCLE on repeat-aliased yeast loci (zero false certifications), while certifying the true `{Human, Chimp} | {Mouse, Rat}` split directly from raw unaligned DNA on a 16-locus Ensembl mammalian coding control. [Read the article](https://lixiviant.ai/analyses/unaligned-quartet-splits/).

[Workflow documentation](https://lixiviant.ai/docs/modules/sequence/)
