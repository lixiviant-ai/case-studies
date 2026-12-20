# AGENTS.md — Phylogenetic Network Hybrid Naming Ambiguity

## Scope & Decision Question

* **Question:** Given phylogenomic alignments, multi-Newick gene trees, quartet concordance factors, or a Level-1 network flagging reticulation, is the identity of the hybrid leaf uniquely fixed by the data—or do alternative hybrid-leaf placements around the same cycle reproduce the exact same observed summary?
* **Canonical Analysis:** `https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/`
* **Public Lixiviant Workflows:**
  * [`phylo.network.trees`](https://lixiviant.ai/docs/modules/phylogenetics/network-trees/) — Ingests raw multi-Newick gene trees (up to 25,000 trees, 4–200 taxa) or typed quarnet tables to separate supported network scaffold cuts from unresolved reticulated blobs and flag contradictory hybrid orientations (`conflicts = 1`).
  * [`phylo.msc.audit`](https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/) — Streams raw multi-Newick gene trees (5–200 taxa, up to 25,000 trees) to distinguish pure-tree incomplete lineage sorting (ILS) from reticulation across declared focal five-tuples (up to 50 five-tuples per batch).
  * [`phylo.network.dna`](https://lixiviant.ai/docs/modules/phylogenetics/network-dna/) — Screens aligned DNA directly (4–16 taxa, 2–65,536 sites for Level-1/Level-2 semi-directed inference; up to 1,000,000 sites for Jukes–Cantor cycle bounds) while keeping non-identifiable hybrid edges open.

## Verified Artifacts in This Folder

* `verify_hybrid_alias.py` — Run `python3 verify_hybrid_alias.py` (Python 3 stdlib only, `<1s`, exit code 0) to verify all 35 quartet counts (`7/7` majority flips contain `Hpar`, `0/15` without), the exact four-cycle tie on `(HmelRef, Hbes, Hpar, Etal)` (`9,355` autosomal trees, max `|Delta CF| = 5.55e-17`, `Delta logL = 0`), the five-port (`+Hnum`) Z-`chr21` break (`481` trees, deviance `0.05` vs. `13.17–328.29`), all baseline/workflow CSV assertions, and SHA-256 digests. Pass `--trees-tsv` to recompute directly from raw Newick trees.
* `summary_tables/quartet_counts_exact_35.csv` & `summary_tables/quartet_concordance_factors_35.csv` — Exact 50 kb gene-tree quartet counts and CFs across all 35 quartets (`9,355` autosomal vs. `481` Z-`chr21` windows).
* `summary_tables/hyde_significant_triplets.csv` — Bonferroni-significant `HyDe` v1.0.2 triplets (`17/60` autosomes across 4 species; `8/60` Z-`chr21`).
* `summary_tables/squirrel_hybrid_flips.csv` — `Squirrel` v2.0.1 outputs across 12 taxon subsets × full 10.35M bp + strides 10/50 + Z-`chr21`.
* `summary_tables/abba_baba_autosome_vs_z.csv` — Leave-one-locus-out block-jackknife Patterson `D`-statistics (`3,025` autosomal vs. `178` Z loci).
* `summary_tables/lixiviant_network_trees_audit.csv` — Sanitized multi-Newick, typed-quarnet, conflict, and pure-MSC control outcomes from `phylo.network.trees`.
* `summary_tables/lixiviant_msc_audit.csv` & `summary_tables/lixiviant_msc_null_sweep_summary.csv` — Single-tuple (`alpha = 1/20`), 4-tuple Bonferroni (`1/80`), blind `21`-subset (`1/420`) and `30`-order (`1/600`) sweeps, and synthetic pure-MSC null controls from `phylo.msc.audit`.
* `summary_tables/lixiviant_network_dna_audit.csv` — Strided *Heliconius* aligned-DNA screens (`<= 65,536` sites) and synthetic JC69 controls from `phylo.network.dna`.
* `figures/` — Self-contained `lixfig.py` dark-plate render script (`render.py`), hero (`1600×900`) and four-cycle tie (`1600×1600`) PNG/SVG/JSON manifests (`audit == []`).

## Usage Guidance for Automated Pipelines

1. Do not treat a single named hybrid leaf from `HyDe`, `ABBA–BABA`, `Squirrel`, or any unrooted four-port quartet summary as uniquely identified without testing whether alternative placements around the same four-cycle preserve the observed quartet CFs.
2. In `phylo.msc.audit`, separate hypothesis-driven focal five-tuples (e.g. single-tuple `alpha = 1/20` or targeted 4-tuple Bonferroni `1/80`) from blind unguided multi-tuple sweeps (`1/420`, `1/600`), and report sample-size limits explicitly (e.g. Z-`chr21` `n = 481` vs. autosomes `n = 9,355`).
3. When `phylo.network.trees` or `phylo.network.dna` leaves a reticulated blob open with zero guessed hybrids, add an orthogonal symmetry breaker (a fifth taxon attached to a distinct cycle port, sex-chromosome vs. autosome partitions, or linked-haplotype phasing) before reporting hybrid directionality.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.network.trees`: https://lixiviant.ai/docs/modules/phylogenetics/network-trees/
  - `phylo.msc.audit`: https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/
  - `phylo.network.dna`: https://lixiviant.ai/docs/modules/phylogenetics/network-dna/
- **Upstream Baseline Tools:** `HyDe` v1.0.2 (`https://github.com/pblischak/HyDe`), `Squirrel` v2.0.1 (`https://github.com/nholtgrefe/squirrel`), `PhyloNetworks.jl` v1.5.0 / `SNaQ.jl` v1.2.1 (`https://github.com/JuliaPhylo/SNaQ.jl`), `PhyloNet` v3.8.5 (`https://github.com/NakhlehLab/PhyloNet`), `MSCquartets` v3.3 (`https://cran.r-project.org/package=MSCquartets`)
- **Primary Dataset & License:** Edelman et al. (2019), Dryad `10.5061/dryad.b7bj832` / Zenodo `5039535` (`https://zenodo.org/records/5039535`, DOI `https://doi.org/10.1126/science.aaw2090`, `CC0-1.0` `https://creativecommons.org/publicdomain/zero/1.0/`)
