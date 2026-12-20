# Agent Navigation & Verification Contract

This folder is the sanitized public companion package for:
`https://lixiviant.ai/analyses/unaligned-quartet-splits/`

## Fast Verification Command

Run this first to verify every SHA-256 digest, gap-erasure identity, polyglutamine `CAG` count, complete-case Jukes-Cantor four-point split, cohort flip denominator, positive/null control, and staged result table directly from the frozen files:

```bash
python verify_quartet_aligner_flip.py
```

Expected exit code: `0`, ending with `ALL CHECKS PASSED`.

## Public Lixiviant Workflows Covered

1. `sequence.alignment-uniform-phylogeny.v1` — Alignment-free quartet split inference directly from unaligned orthologous DNA across up to 256 loci, 4 to 128 taxa (with partial taxon occupancy per locus), and up to 10,000 bp per locus (`gtr_tkf92` default, plus `banded_indel` and `jc_tkf91` options): `https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/`
2. `sequence.quartet-masking-bounds.v1` — Exact K80 and equal-input masking breakdown thresholds (`analysis: threshold`) and finite-sample masked IUPAC alignment survivor testing (`analysis: hard_cap`, with `skip_gapped_columns` default or `reject`): `https://lixiviant.ai/docs/modules/sequence/quartet-masking-bounds/`
3. `phylo.sequence.audit` — Fixed-alignment unrooted split auditing with lossless site-pattern compression, per-quartet gap-adversary overturn budgets (10% default gap budget, `alpha = 0.05`), base-composition and `Ti/Tv` adequacy gates, and `gtr`, `tn93`, `jc69`, and `tn93_eigenchannel` modes: `https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/`

## Scope Boundaries

- Primary yeast aligner comparisons use strict 1-to-1 single-copy YGOB v7 orthologs (`3,754` total; `1,712` indel-rich pure `A/C/G/T` loci of `300`–`1,500 bp` with `>= 15 bp` length span; top `150` loci / `600` quartets screened). The top-flips table contains `24` data rows (`23/24 = 95.8%` ClustalW vs. MUSCLE flips under both `JC` and `HKY+G`; `12/24 = 50.0%` MFP, `13/24 = 54.2%` HKY+G, `10/24 = 41.7%` JC MUSCLE v5.3 vs. MAFFT v7.526 flips in IQ-TREE 3.1.4).
- Alignment-uniform verdicts depend on declared substitution/indel model contracts and orthology: under `jc_tkf91` and `banded_indel`, `sequence.alignment-uniform-phylogeny.v1` resolves `{Human, Chimp} | {Mouse, Rat}` on the 16-locus Ensembl CC0 mammalian control, whereas the stricter block-indel `gtr_tkf92` default resolves its 256 bp synthetic positive (`{A, B} | {C, D}`) and conservatively abstains on mammals. Raw yeast `Q1` panels (`32`–`150` loci) abstain under `banded_indel` because yeast third-codon saturation compresses the 2+2 site balance to roughly `2:1` (`1,027:511:510`) versus `607:1` in mammals.
- `phylo.sequence.audit` evaluates fixed alignments conditionally (`10%` default gap budget, `alpha = 0.05`); single-run zero-indel `Q1`–`Q3` panels used longest-locus subsets (`58`–`65.5 kb`), while the full 73-locus 6-species zero-indel panel (`54,285 bp`) resolves `11/15` quartets (`11/11` true, `0` false).
- All staged inputs and tables are strictly public and openly licensed. Do not infer undocumented API internals from this folder.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/unaligned-quartet-splits/
- **Lixiviant Workflows:**
  - `sequence.alignment-uniform-phylogeny.v1`: https://lixiviant.ai/docs/modules/sequence/alignment-uniform-phylogeny/
  - `sequence.quartet-masking-bounds.v1`: https://lixiviant.ai/docs/modules/sequence/quartet-masking-bounds/
  - `phylo.sequence.audit`: https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/
- **Upstream Baseline Tools:** `IQ-TREE 3` v3.1.4 (`https://github.com/iqtree/iqtree3/releases/tag/v3.1.4`), `MUSCLE` v5.3 (`https://github.com/rcedgar/muscle/releases/tag/v5.3`), `MAFFT` v7.526 (`https://mafft.cbrc.jp/alignment/software/`), `ClustalW` 2.1 (`http://www.clustal.org/clustal2/`)
- **Primary Dataset & License:** Byrne & Wolfe (2005), `YGOB v7` (`http://ygob.ucd.ie/ygob/data/v7-Aug2012/`, DOI `https://doi.org/10.1101/gr.3672305`, open academic archive `https://ygob.ucd.ie/`); Yates et al. (2026) / Harrison et al. (2024), `Ensembl REST` (`https://rest.ensembl.org/`, DOI `https://doi.org/10.1093/nar/gkaf1239`, `CC0` `https://creativecommons.org/publicdomain/zero/1.0/`)
