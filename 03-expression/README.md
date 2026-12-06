# Expression case studies

How much confidence can a transcript- or gene-level expression study support with the reads and donors available?

- [Same short reads, opposite fold-change sign—settled by full-length long reads](short-read-isoform-sign-reversals/): In ENCODE LRGASP H1-hESC vs. H1-DE triplicates, both DESeq2 and Swish call `KAT7` (`ENST00000424009.6`) down two-fold while matched PacBio long reads show it rising in all three replicates (`+0.82 log2FC`). Evaluated on Illumina short reads alone, Lixiviant confirms 74.7% of confident DESeq2 calls as sign-resolved (98.65% PacBio match) and flags the unresolved minority—which flips sign 2.5× more often (8.2× in pure structural ties). [Read the article](https://lixiviant.ai/analyses/short-read-isoform-sign-reversals/).

[Workflow documentation](https://lixiviant.ai/docs/modules/expression/)
