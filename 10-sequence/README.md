# Sequence case studies

Where do the reads support more than one alignment or phase?

- [Same four unaligned yeast genes, 100% vs. 97% bootstrap support for opposite trees](unaligned-quartet-splits/): Across 150 four-species *Saccharomycetaceae* orthologs from the Yeast Gene Order Browser, `MUSCLE v5` and `ClustalW` flip the IQ-TREE2 quartet split on 17 loci (11.3%) — including `YKR045C` at 100% vs. 97% UFBoot and the reversed `YER046W` control at 95% vs. 75%. Lixiviant's alignment-free audit (`sequence.alignment-uniform-phylogeny.v1`) abstains across all 17 disputed loci (zero false certifications), while certifying 16/16 positive-control mammalian orthologs (`phylo.sequence.tn93.raw` and `sequence.alignment-uniform-phylogeny.v1`). [Read the article](https://lixiviant.ai/analyses/unaligned-quartet-splits/).

[Workflow documentation](https://lixiviant.ai/docs/modules/sequence/)
