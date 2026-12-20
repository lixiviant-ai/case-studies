# Data Provenance — Unaligned Quartet Splits

## Primary Biological Datasets

### 1. Yeast Single-Copy Synteny Orthologs (YGOB v7)
- **Source:** Yeast Gene Order Browser (YGOB), Version 7 (August 2012 release), open academic download archive (`http://ygob.ucd.ie/ygob/data/v7-Aug2012/`, portal `https://ygob.ucd.ie/`).
- **Citation:** Byrne, K. P. & Wolfe, K. H. (2005). The Yeast Gene Order Browser: Combining curated homology and syntenic context reveals gene fate in polyploid species. *Genome Research*, 15(10), 1456–1461. https://doi.org/10.1101/gr.3672305
- **Archive Files & SHA-256 Digests (verified in `verifier_inputs/sha256_manifest.json`):**
  - `README` (`4,958 B`, SHA-256 `162fb37cf0f7a50b44fae47f0d2c2f9b126b728660b65d9bee8d3175af8317f6`)
  - `Pillars.tab` (`2,778,211 B`, SHA-256 `162c1919b762f34006d0be8ea00b090531ea6c67be43d63b6bf683c4bc48212b`)
  - `NT.fsa` (`177,903,303 B`, SHA-256 `598745310d81f588e689c55d71cdb04c6622188d95f3bf36a12e27a8269b7ff5`)
- **Ortholog Selection Criteria:** Strict 1-to-1 single-copy synteny pillars across six Saccharomycetaceae species (*S. cerevisiae*, *S. mikatae*, *S. kudriavzevii*, *S. uvarum*, *N. castellii*, and *L. kluyveri*) with all whole-genome-duplication Position 2 paralog slots empty (`---`) and a present Ancestral Gene Order anchor (`3,754` strict single-copy orthologs). Filtering to pure `A/C/G/T` nucleotide coding sequences of `300`–`1,500 bp` with inter-species length span at least `15 bp` yields `1,712` indel-rich loci (top `150` by span / `600` canonical quartets screened). Zero-indel strict 6-species equal-length panels contain `1,046` (`Q1`), `188` (`Q2`), `168` (`Q3`), `79` (`Q4`), and `73` all-6-species equal-length loci (`54,285 bp`).

### 2. Mammalian Positive-Control Coding Orthologs (Ensembl CC0)
- **Source:** Ensembl REST API (`https://rest.ensembl.org/homology/symbol/human/<gene>?type=orthologues;sequence=cds;aligned=0`), released under CC0 1.0 Universal (`https://creativecommons.org/publicdomain/zero/1.0/`).
- **Citations:** Yates, A. D. et al. (2026). Ensembl 2026. *Nucleic Acids Research*, 54(D1), D1053–D1060. https://doi.org/10.1093/nar/gkaf1239; Harrison, P. W. et al. (2024). Ensembl 2024. *Nucleic Acids Research*, 52(D1), D891–D899. https://doi.org/10.1093/nar/gkad1049
- **Panel Selection Criteria:** 16 strict 1-to-1 single-copy coding orthologs (`COX4I1`, `SOD1`, `NDUFB7`, `NDUFA5`, `RPA3`, `NDUFB9`, `FABP3`, `S100A4`, `RPS15A`, `RPL27`, `SEC61B`, `LSM5`, `RPL32`, `RPS23`, `LSM3`, `RPS18`) across *Homo sapiens*, *Pan troglodytes*, *Mus musculus*, and *Rattus norvegicus* (`6,333 bp` total, minimum pairwise identity `81.8%`, pure `A/C/G/T`, `607:1:1` 2+2 informative site balance), archived in `verifier_inputs/positive_control_mammals_16loci.json`.

### 3. Synthetic Controls
- **1,200 bp Exact Symmetric Null Control:** Constructed 4-taxon pure `A/C/G/T` sequence quartet (`T1, T2, T3, T4`) with every pairwise Hamming distance equal to `288/1,200` (`24.0%`) and exact `120:120:120` 2+2 informative site patterns (JC four-point spread `< 1e-12`), archived in `verifier_inputs/quartet_sequences_and_alignments.json` under `negative_control_symmetric_quartet_1200bp.fa`.
- **256 bp Synthetic Positive Control:** Documented 4-taxon synthetic coding quartet (`A, B, C, D`; true split `{A, B} | {C, D}`) exercising the default `gtr_tkf92` mode of `sequence.alignment-uniform-phylogeny.v1`.

## Upstream Baseline Software Versions

- **IQ-TREE 3 v3.1.4** (`2026-09-10`, `https://github.com/iqtree/iqtree3/releases/tag/v3.1.4`): Default ModelFinder (`-m MFP`) plus fixed parity models (`-m JC`, `-m HKY+G`, `-m GTR+G`), `-B 1000 -alrt 1000 --seed 20261220`. Wong, T. K. F. et al., *Molecular Biology and Evolution* 43(5), msag117 (2026). https://doi.org/10.1093/molbev/msag117
- **IQ-TREE 2 v2.4.0** (historical 24-quartet ClustalW-vs-MUSCLE audit preserved in `verifier_inputs/top_flipped_quartets_iqtree_audit.csv`). Minh, B. Q. et al., *Molecular Biology and Evolution* 37(5), 1530–1534 (2020). https://doi.org/10.1093/molbev/msaa015
- **MUSCLE v5.3** (`2024-11-10`, `https://github.com/rcedgar/muscle/releases/tag/v5.3`): Default `-align` (both frozen 6-species projection and fresh 4-taxon direct alignments verified). Edgar, R. C., *Nature Communications* 13(1), 6968 (2022). https://doi.org/10.1038/s41467-022-34630-w
- **MAFFT v7.526** (`2024-04-26`, `https://mafft.cbrc.jp/alignment/software/`): Both default `--auto` and high-accuracy `L-INS-i` (`--localpair --maxiterate 1000`; identical alignments on `YKR045C`, `YER046W`, and `YGL081W`). Katoh, K. & Standley, D. M., *Molecular Biology and Evolution* 30(4), 772–780 (2013). https://doi.org/10.1093/molbev/mst010
- **ClustalW 2.1** (`http://www.clustal.org/clustal2/`): Final classic release (`-ALIGN -OUTPUT=FASTA -TYPE=DNA -QUIET`), verified byte-for-byte for gap-erasure identity. Larkin, M. A. et al., *Bioinformatics* 23(21), 2947–2948 (2007). https://doi.org/10.1093/bioinformatics/btm404

## Live Lixiviant Workflows Executed

- `sequence.alignment-uniform-phylogeny.v1` (`https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/`): Default `gtr_tkf92`, plus `banded_indel` (up to `150` raw `Q1` loci and `48`-locus partial-occupancy 6-species panels) and `jc_tkf91`.
- `sequence.quartet-masking-bounds.v1` (`https://lixiviant.ai/docs/modules/sequence/quartet-masking-bounds/`): Exact `threshold` (`k80`, `equal_input`) and finite-sample `hard_cap` (`skip_gapped_columns` default vs. `reject`).
- `phylo.sequence.audit` (`https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/`): Conditional fixed-alignment quartet audit (`gtr`, `tn93`, `jc69`, and `tn93_eigenchannel`; default 10% gap budget, `alpha = 0.05`).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/unaligned-quartet-splits/
- **Lixiviant Workflows:**
  - `sequence.alignment-uniform-phylogeny.v1`: https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/
  - `sequence.quartet-masking-bounds.v1`: https://lixiviant.ai/docs/modules/sequence/quartet-masking-bounds/
  - `phylo.sequence.audit`: https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/
- **Upstream Baseline Tools:** `IQ-TREE 3` v3.1.4 (`https://github.com/iqtree/iqtree3/releases/tag/v3.1.4`), `MUSCLE` v5.3 (`https://github.com/rcedgar/muscle/releases/tag/v5.3`), `MAFFT` v7.526 (`https://mafft.cbrc.jp/alignment/software/`), `ClustalW` 2.1 (`http://www.clustal.org/clustal2/`)
- **Primary Dataset & License:** Byrne & Wolfe (2005), `YGOB v7` (`http://ygob.ucd.ie/ygob/data/v7-Aug2012/`, DOI `https://doi.org/10.1101/gr.3672305`, open academic archive `https://ygob.ucd.ie/`); Yates et al. (2026) / Harrison et al. (2024), `Ensembl REST` (`https://rest.ensembl.org/`, DOI `https://doi.org/10.1093/nar/gkaf1239`, `CC0` `https://creativecommons.org/publicdomain/zero/1.0/`)
