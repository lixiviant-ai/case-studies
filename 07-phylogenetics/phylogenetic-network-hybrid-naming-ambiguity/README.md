# Phylogenetic Network Hybrid Naming Ambiguity (*Heliconius* Case Study)

**Public Answer Page:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/  
**Lixiviant Workflows:** `phylo.network.quarnet.raw`, `phylo.hybrid.raw`

## Summary

Across 10,350,165 complete autosomal sites (3,025 loci) and 9,355 autosomal 50 kb sliding-window gene trees from the *Heliconius melpomene*–silvaniform butterfly radiation (Edelman et al., *Science* 2019; Dryad `10.5061/dryad.b7bj832`, CC0-1.0), standard introgression and Level-1 network methods clearly detect reticulation—yet collectively name **all six ingroup species (plus the `{Hnum, Hpar}` clade)** as the hybrid:

* **HyDe v1.0.2** flags 17 of 60 ordered autosomal triplets ($p < 0.01/60$), naming four different species (*H. pardalinus*, *H. numata*, *H. melpomene*, *H. timareta*) as the hybrid, and still flags 8 of 60 triplets on Z chromosome `chr21`.
* **Squirrel v2.0.1** flips its named hybrid across *H. besckei*, *H. pardalinus*, and *H. melpomene* even on all 10,350,165 autosomal sites (zero subsampling), and across six distinct calls (`{Hnum, Hpar}`, `Hbes`, `Hpar`, `HmelRef`, `Hcyd`, `Hnum`) across 12 five-to-seven-taxon subsets and uniform site strides—while outputting a 0-reticulation pure tree on all 12 subsets of Z chromosome `chr21`.
* **Exact 4-cycle quartet tie:** On the reticulated quartet `(HmelRef, Hbes, Hpar, Etal)` (4,988 vs. 2,881 vs. 1,486 autosomal windows), all four hybrid-leaf placements around the circular order `HmelRef – Hpar – Hbes – Etal` reproduce the observed quartet concordance factors (0.533191, 0.307964, 0.158846) and multinomial log-pseudolikelihood (−9,263.975610) identically.
* **Lixiviant audit & tie-breakers:** `phylo.network.quarnet.raw` certifies the reliable scaffold splits (`{HmelRef, Hcyd, Htim}` and `{Hcyd, Htim}` on autosomes; adding `{Hbes, Hnum}` on Z chromosome `chr21`) while keeping the reticulated blob explicitly open rather than inventing a hybrid leaf, and `phylo.hybrid.raw` certifies reticulation on autosomal locus panels without forcing a hybrid name. Adding the 5th cycle port `Hnum` and contrasting autosomes against Z chromosome `chr21` breaks the 4-way symmetry: deleting `Hpar` uniquely recovers the non-flipped tree quartet `(HmelRef, Hbes, Hnum, Etal)` (82.95% on Z-chr, deviance 0.05 vs. 13.17–328.29 for other candidates), and 7 of 7 majority-topology flips across all 35 quartets involve `Hpar` (0 of 15 without `Hpar`).

## Quick Verification (Zero Dependencies, <1 Second)

```bash
python3 verify_hybrid_alias.py
```

`verify_hybrid_alias.py` uses only the Python 3 standard library to check:
1. Exact zero-residual equivalence (`Max |Delta CF| < 1e-15`, `Delta logL = 0.000000`) across all four candidate hybrid placements on `(HmelRef, Hbes, Hpar, Etal)`.
2. Exact 5-port tree-deviance separation when adding `Hnum` and contrasting autosomes (`chr1–20`) against Z chromosome `chr21`.

## Full Baseline Reproduction

```bash
bash fetch_public_data.sh ./public_data
pip install phyde==1.0.2 physquirrel==2.0.1 biopython numpy
python3 run_baseline.py --data-dir ./public_data --out-dir ./baseline_out
```

## Directory Contents

* `verify_hybrid_alias.py` — Zero-dependency Python 3 verifier for the 4-cycle tie and 5-port / Z-chromosome tie-breaker.
* `fetch_public_data.sh` — Checksum-verified downloader for the CC0-1.0 *Heliconius* Zenodo mirror (`5039535`).
* `run_baseline.py` — Reproduces `HyDe v1.0.2`, `Squirrel v2.0.1`, Patterson ABBA–BABA block-jackknife, and 50 kb gene-tree quartet concordance factors.
* `summary_tables/` — Sanitized CSV tables covering all 35 quartets, `HyDe` calls, `Squirrel` subset/stride flips, ABBA–BABA contrasts, and Lixiviant audit summaries.
* `figures/figure_hybrid_naming.png` — Two-panel summary figure.
* `DATA_PROVENANCE.md` — Full citation, license (`CC0-1.0`), and SHA-256 manifest.
* `AGENTS.md` — Machine-readable summary for autonomous research agents.
