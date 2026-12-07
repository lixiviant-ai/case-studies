# Variant case studies

Do two callsets describe the same change using different VCF records, or do sequence breakpoint graphs leave circular ecDNA and chromosomal HSR topologies indistinguishable?

- [Same Breakpoint Graph, Opposite Biology: Why Chromosomal HSRs Pass as Circular ecDNA in WGS and Long Reads](ecdna-hsr-amplicon-ties/): Across 32 `GRCh38` focal amplicons from AmpliconRepository (`COLO320HSR`, `GBM39HSR`, `PC3HSR`, and matched `DM`/CoRAL cohorts), all 22 cyclic ecDNA-called amplicons fit both detached circular ecDNA and 0-circle chromosomal tandem HSRs with zero discrepancy through 100 kb reads (resolving 0 / 22 at ≤100 kb under either mapped-anchor or ectopic models), while all 10 non-cyclic controls are excluded and metaphase DNA FISH or CRISPR-CATCH PFGE resolves all 22 ties. [Read the article](https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/).
- [Same diploid DNA marked discordant, opposite cis/trans phases marked concordant](hg002-callset-equivalence-and-phasing/): Auditing DeepVariant 1.5.0 vs. GATK 4.2.5.0 on NIST GIAB HG002 across 273 Challenging Medically Relevant Genes shows 42 of 120 mutually discordant post-norm windows (including `PRKCG`, `KMT2C`, and `FXN`) encode identical `T2T-Q100` diploid DNA, while 211 of 369 row-concordant `0/1` coding pairs split 121 cis vs. 90 trans—and multi-block amplicon design resolves full coding transcripts with 1–2 gap-bridging amplicons. [Read the article](https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/).

[Workflow documentation](https://lixiviant.ai/docs/modules/variant/)
