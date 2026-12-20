---
name: phylogenetic-network-hybrid-naming-audit
description: Audit whether phylogenomic reticulation calls uniquely identify the hybrid species or tie across four-cycle placements, using standalone quartet checks and live Lixiviant phylogenetics workflows.
---

# Skill: Auditing Hybrid-Leaf Identifiability in Phylogenetic Networks

Use this procedure whenever a phylogenomic analysis (`HyDe`, `Squirrel`, `SNaQ`, `PhyloNet`, `NANUQ`, or `ABBA–BABA`) flags hybridization in a multi-species radiation and reports a named hybrid species.

## Workflow Steps

1. **Run baseline screens and inspect subset/density stability:**
   - Run `HyDe` v1.0.2 (`https://github.com/pblischak/HyDe`) across all ordered triplets with Bonferroni control ($p < 0.01 / m$) and `Squirrel` v2.0.1 (`https://github.com/nholtgrefe/squirrel`) across full alignments, uniform site strides, and taxon subsets (5–7 taxa).
   - Flag any case where the named hybrid shifts across methods, subsets, or site density.
2. **Check four-cycle quartet symmetry offline:**
   - Compute empirical quartet concordance factors across sliding-window or locus gene trees (`verify_hybrid_alias.py`).
   - Test all four hybrid-leaf placements around any asymmetric four-cycle (`auto_minor_chi2` elevated): under an unrooted Level-1 MSC four-cycle (Solís-Lemus & Ané, 2016; Baños, 2019; Allman et al., 2024), all four placements induce the exact same two displayed quartet trees and tie to machine precision ($\Delta \log L = 0$).
3. **Audit raw multi-Newick gene trees with [`phylo.network.trees`](https://lixiviant.ai/docs/modules/phylogenetics/network-trees/):**
   - Upload the multi-Newick gene-tree file directly (`majority_fraction = 1/2` and sensitivity check `3/5`, `corruption_budget_units = 0`) to lock supported scaffold cuts while holding unidentifiable reticulated blobs open.
   - Use typed quarnet mode to test candidate cycle orientations and detect contradictory hybrid-leaf votes (`conflicts = 1`).
4. **Separate pure-tree ILS from reticulation with [`phylo.msc.audit`](https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/):**
   - Submit biologically ordered focal five-tuples (`alpha = 1/20` single-tuple or targeted Bonferroni batch) directly on the raw multi-Newick gene trees.
   - Keep focal hypothesis tests separate from blind all-subset or all-ordering sweeps, and include a pure-MSC null control to confirm zero false rejections.
5. **Screen aligned DNA directly with [`phylo.network.dna`](https://lixiviant.ai/docs/modules/phylogenetics/network-dna/):**
   - Within the 65,536-site Level-1 semi-directed limit (or up to 1,000,000 sites for Jukes–Cantor cycle bounds), check whether sequence-level invariants lock any cuts or properly hold low-divergence alignments open without guessing hybrid edges.
6. **Break four-port symmetry with orthogonal structure:**
   - Add a fifth taxon attached to a fifth distinct cycle port (not a close sister on an existing port) and contrast low-introgression genomic partitions (such as Z chromosome `chr21` vs. autosomes in *Heliconius*).
   - Confirm that deleting the candidate hybrid uniquely minimizes pure-MSC quartet tree deviance (`2 * Delta logL`) and explains majority-topology flips across partitions.

## Quick Local Check

```bash
python3 verify_hybrid_alias.py
```

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.network.trees`: https://lixiviant.ai/docs/modules/phylogenetics/network-trees/
  - `phylo.msc.audit`: https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/
  - `phylo.network.dna`: https://lixiviant.ai/docs/modules/phylogenetics/network-dna/
- **Upstream Baseline Tools:** `HyDe` v1.0.2 (`https://github.com/pblischak/HyDe`), `Squirrel` v2.0.1 (`https://github.com/nholtgrefe/squirrel`), `PhyloNetworks.jl` v1.5.0 / `SNaQ.jl` v1.2.1 (`https://github.com/JuliaPhylo/SNaQ.jl`), `PhyloNet` v3.8.5 (`https://github.com/NakhlehLab/PhyloNet`), `MSCquartets` v3.3 (`https://cran.r-project.org/package=MSCquartets`)
- **Primary Dataset & License:** Edelman et al. (2019), Dryad `10.5061/dryad.b7bj832` / Zenodo `5039535` (`https://zenodo.org/records/5039535`, DOI `https://doi.org/10.1126/science.aaw2090`, `CC0-1.0` `https://creativecommons.org/publicdomain/zero/1.0/`)
