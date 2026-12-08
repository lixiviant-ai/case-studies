# Data Provenance — Unaligned Quartet Splits

## Primary Biological Datasets

### 1. Yeast Single-Copy Synteny Orthologs (YGOB v7)
- **Source:** Yeast Gene Order Browser (YGOB), Version 7 (August 2012 release)
- **Citation:** Byrne, K. P. & Wolfe, K. H. (2005). The Yeast Gene Order Browser: Combining curated homology and syntenic context reveals gene fate in polyploid species. *Genome Research*, 15(10), 1456–1461. https://doi.org/10.1101/gr.3672305
- **Files Retrieved:** `Pillars.tab`, `NT.fsa`, and `README` from the official YGOB v7 open academic download archive (https://ygob.ucd.ie/).
- **Ortholog Selection Criteria:** Strict 1-to-1 single-copy synteny pillars across six Saccharomycetaceae species (*S. cerevisiae*, *S. mikatae*, *S. kudriavzevii*, *S. uvarum*, *N. castellii*, and *L. kluyveri*) with all whole-genome-duplication Position 2 paralog slots empty (`---`), a present Ancestral Gene Order anchor, pure `A/C/G/T` nucleotide coding sequences, lengths 300–1,500 bp, and inter-species length span at least 15 bp for the indel-rich screen (1,712 eligible loci; top 150 by length span screened). Zero-indel panels for `phylo.sequence.tn93.raw` use all strict Position-1 single-copy equal-length coding pillars per quartet up to the 262,144-site cap.

### 2. Mammalian Positive-Control Coding Orthologs (Ensembl CC0)
- **Source:** Ensembl REST API (`rest.ensembl.org/homology/symbol/human/<gene>?type=orthologues;sequence=cds;aligned=0`), CC0 public domain.
- **Citation:** Harrison, P. W. et al. (2024). Ensembl 2024. *Nucleic Acids Research*, 52(D1), D891–D899. https://doi.org/10.1093/nar/gkad1049
- **Panel Selection Criteria:** 16 strict 1-to-1 single-copy coding orthologs (`COX4I1`, `SOD1`, `NDUFB7`, `NDUFA5`, `RPA3`, `NDUFB9`, `FABP3`, `S100A4`, `RPS15A`, `RPL27`, `SEC61B`, `LSM5`, `RPL32`, `RPS23`, `LSM3`, `RPS18`) across *Homo sapiens*, *Pan troglodytes*, *Mus musculus*, and *Rattus norvegicus* (6,333 bp total, minimum pairwise identity 81.8%, pure A/C/G/T coding sequences), frozen in `data/positive_control_mammals_16loci.json`.

## Baseline Software Versions

- **ClustalW 2.1:** Official EBI release (`-ALIGN -OUTPUT=FASTA -TYPE=DNA -QUIET`). Larkin et al., *Bioinformatics* 23(21), 2947–2948 (2007). https://doi.org/10.1093/bioinformatics/btm404
- **MUSCLE v5.3:** Official Win64 release (`-align`). Edgar, *Nature Communications* 13, 6968 (2022). https://doi.org/10.1038/s41467-022-34630-w
- **IQ-TREE 2.4.0:** Official Windows release (`-m JC`, `-m HKY+G`, `-m GTR+G`, `-B 1000`, `-alrt 1000`). Minh et al., *Molecular Biology and Evolution* 37(5), 1530–1534 (2020). https://doi.org/10.1093/molbev/msaa015

## Lixiviant Workflows Executed

- `sequence.alignment-uniform-phylogeny.v1` (Jukes-Cantor + TKF91 alignment-uniform quartet model; mammalian positive control at indel rate = 0.000005, branch exposure = 0.5, minimum sequence fidelity = 0.75, gap penalty = 4, α = 0.05; yeast exon calibration at indel rate = 0.002, branch exposure = 0.5, minimum sequence fidelity = 0.70, gap penalty = 4, α = 0.05, plus cross-check under the tighter mammalian parameter set).
- `phylo.sequence.jc.raw` (Jukes-Cantor model, α = 0.05, evaluated across complete ungapped four-taxon columns).
- `phylo.sequence.tn93.raw` (Tamura-Nei 1993 / HKY channel model, α = 0.05, evaluated across complete ungapped four-taxon columns).
