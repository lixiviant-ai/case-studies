# AGENTS.md — Phylogenetic Network Hybrid Naming Ambiguity

## Scope & Decision Question

* **Question:** Given genomic site-pattern summaries, quartet concordance factors, or a Level-1 phylogenetic network output flagging reticulation, is the identity of the hybrid leaf uniquely determined by the data—or do competing hybrid-leaf placements explain the exact same observed summary?
* **Public Answer Page:** `https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/`
* **Applicable Lixiviant Workflows:**
  * `phylo.network.quarnet.raw` — Separates supported network scaffold cuts from unresolved reticulated blobs and detects contradictory hybrid-leaf assignments across a blob.
  * `phylo.hybrid.raw` — Distinguishes a reticulation signature (candidate tier, unnamed hybrid) from resolved hybrid identification when tie-breaking observations are supplied.
  * `phylo.network.dna.raw` — Screens aligned DNA directly for covered scaffold cuts and local Level-1 cycle restrictions.

## Verified Artifacts in This Folder

* `verify_hybrid_alias.py` — Run `python3 verify_hybrid_alias.py` (Python 3 stdlib only, exit code 0) to verify both the exact 4-cycle hybrid-naming tie on `(HmelRef, Hbes, Hpar, Etal)` (`9,355` autosomal 50 kb windows) and its resolution via the 5th cycle port `Hnum` and Z chromosome `chr21` (`481` windows).
* `summary_tables/squirrel_hybrid_flips.csv` — `Squirrel v2.0.1` outputs across 12 taxon subsets × 2 autosomal site strides plus Z chromosome `chr21`.
* `summary_tables/hyde_significant_triplets.csv` — Bonferroni-significant `HyDe v1.0.2` triplets on autosomes (`17/60`) and Z chromosome `chr21` (`8/60`).
* `summary_tables/abba_baba_autosome_vs_z.csv` — Leave-one-locus-out block-jackknife Patterson `D`-statistics (`3,025` autosomal vs. `178` Z loci).
* `summary_tables/quartet_concordance_factors_35.csv` — Empirical 50 kb sliding-window quartet concordance factors across all 35 quartets (`7/7` majority flips contain `Hpar`; `0/15` excluding `Hpar` flip).
* `summary_tables/lixiviant_network_and_hybrid_audit.csv` — Sanitized outcomes from `phylo.network.quarnet.raw` and `phylo.hybrid.raw`.

## Usage Guidance for Automated Pipelines

1. Do not treat a single named hybrid leaf from `HyDe`, `ABBA–BABA`, or a 4-port Level-1 network fit as uniquely identified without checking whether alternative hybrid-leaf placements around the same cycle preserve the quartet summary.
2. When `phylo.network.quarnet.raw` returns an unresolved blob or `phylo.hybrid.raw` returns a candidate-only reticulation signature without naming a hybrid, collect an orthogonal symmetry breaker (a 5th taxon port attached to the cycle, sex-chromosome vs. autosome partitions, or linked-read / haplotype observations) before reporting hybrid directionality.
