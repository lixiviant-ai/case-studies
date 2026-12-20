# Phylogenetic Network Hybrid Naming Ambiguity (*Heliconius* Case Study)

**Canonical Analysis:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/  
**Live Lixiviant Workflows:** [`phylo.network.trees`](https://lixiviant.ai/docs/modules/phylogenetics/network-trees/), [`phylo.msc.audit`](https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/), [`phylo.network.dna`](https://lixiviant.ai/docs/modules/phylogenetics/network-dna/)

![Two-panel dark-plate comparison of Heliconius autosomal hybrid calls and four-cycle symmetry breaking from Edelman et al. (2019). Panel A plots a six-species call matrix (Hpar, Hnum, Hbes, HmelRef, Htim, Hcyd) across seven autosomal runs on 10,350,165 sites and 9,355 50 kb gene trees: HyDe v1.0.2 flags 17 of 60 triplets across Hpar, Hnum, HmelRef, and Htim; Squirrel v2.0.1 calls the {Hnum, Hpar} clade at 207k bp, Hbes on 7 taxa at 10.35M bp, Hpar on 5 taxa with Hcyd at 10.35M bp, HmelRef on 5 taxa with Hnum at 10.35M bp, and Hcyd on 5 taxa at 207k bp, naming all six ingroup species; Lixiviant phylo.network.trees places zero hybrid dots, locking two scaffold cuts while holding the reticulated blob open. Panel B stacks two horizontal bar charts: top bars show the autosomal quartet (HmelRef, Hbes, Hpar, Etal) concordance factors across 9,355 windows at 53.3% (4,988), 30.8% (2,881), and 15.9% (1,486), where all four hybrid placements tie identically (Delta logL = 0); bottom bars show five-port (+Hnum) Z-chromosome chr21 pure-tree deviance across 481 windows, where dropping Hpar yields 0.05 deviance (83.0% tree) versus 13.2 for Etal, 150.2 for Hnum, 198.0 for Hbes, and 328.3 for HmelRef.](figures/phylogenetic-network-hybrid-naming-ambiguity-hero.png)

## Summary

Across 10,350,165 complete autosomal sites (3,025 loci) and 9,355 autosomal 50 kb sliding-window gene trees from the *Heliconius melpomene*–silvaniform butterfly radiation (Edelman et al., *Science* 2019; Dryad `10.5061/dryad.b7bj832`, Zenodo `5039535`, `CC0-1.0`), standard introgression and Level-1 network methods clearly detect reticulation while collectively naming **all six ingroup species (plus the `{Hnum, Hpar}` clade)** as the hybrid:

* **`HyDe` v1.0.2** flags 17 of 60 ordered autosomal triplets ($p < 0.01/60$, $0 \le \gamma \le 1$), naming four species (*H. pardalinus*, *H. numata*, *H. melpomene*, *H. timareta*), and still flags 8 of 60 triplets on Z chromosome `chr21` (579,791 sites).
* **`Squirrel` v2.0.1** flips its named hybrid across *H. besckei*, *H. pardalinus*, and *H. melpomene* on all 10,350,165 autosomal sites by taxon subset alone, and produces six distinct calls (`{Hnum, Hpar}`, `Hbes`, `Hpar`, `HmelRef`, `Hcyd`, `Hnum`) across 12 five-to-seven-taxon subsets and uniform site strides—while returning a 0-reticulation pure tree on all 12 subsets of `chr21`.
* **Exact four-cycle quartet tie:** On quartet `(HmelRef, Hbes, Hpar, Etal)` (4,988 vs. 2,881 vs. 1,486 autosomal windows), all four hybrid-leaf placements around circular order `HmelRef – Hpar – Hbes – Etal` reproduce the observed quartet concordance factors (0.533191, 0.307964, 0.158846) and multinomial log-pseudolikelihood (−9,263.975610) identically (max $|\Delta \text{CF}| = 5.55 \times 10^{-17}$).
* **Live Lixiviant audit & symmetry breakers:**
  * [`phylo.network.trees`](https://lixiviant.ai/docs/modules/phylogenetics/network-trees/) ingests all 9,355 raw autosomal gene trees directly (`majority = 1/2, budget = 0`), locking two scaffold cuts (`{HmelRef, Hcyd, Htim}` and `{Hbes, Hnum, Hpar}`) with 0 guessed hybrids, and directly recovers all 3 scaffold cuts on 481 raw `chr21` trees (`(((Hcyd,Htim),HmelRef),(Hbes,Hnum),Etal,Hpar);`) while holding the residual `Hpar` blob open (resolving 3/3 splits into a pure tree once `Hpar` is removed). On typed quarnets, it fits 4/4 four-cycle aliases, locks the five-port `Hpar` `#H1` cycle, and flags mixed or `HmelRef` contradictions (`conflicts = 1`).
  * [`phylo.msc.audit`](https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/) rejects pure-tree ILS on 3 of 3 biologically ordered autosomal `Hpar` single-tuples ($\alpha = 1/20$; defect 0.0177–0.0201, overturn 12–34 loci; 2/4 under 4-tuple Bonferroni at $1/80$) versus 0 of 1 without `Hpar` (defect 0.00399), 0 of 4 on `chr21` ($n = 481$), 0 of 21 and 0 of 30 in blind multiple-testing sweeps, and 0 false rejections across synthetic pure-MSC controls.
  * [`phylo.network.dna`](https://lixiviant.ai/docs/modules/phylogenetics/network-dna/) screens strided *Heliconius* DNA within its 65,536-site Level-1 limit (64,689 autosomal / 57,980 `chr21` sites), keeping *Heliconius* open with 0 guessed hybrids while eliminating wrong splits on 1 of 5 quartets in a divergent 60,000-site JC69 control.
  * Adding fifth cycle port `Hnum` and contrasting autosomes against `chr21` isolates `Hpar`: 7 of 7 majority-topology flips across all 35 quartets include `Hpar` (0 of 15 without `Hpar`), and deleting `Hpar` uniquely recovers pure tree `(HmelRef, Hbes, Hnum, Etal)` (82.95% on `chr21`, deviance 0.05 vs. 13.17–328.29).

## Quick Verification (Zero Dependencies, <1 Second)

```bash
python3 verify_hybrid_alias.py
```

`verify_hybrid_alias.py` uses only the Python 3 standard library to verify:
1. All 35 autosomal vs. Z-`chr21` quartet counts and the 7/7 `Hpar`-exclusive flip partition (pass `--trees-tsv` after fetching Zenodo data to recompute straight from raw Newick trees in `<2s`).
2. Exact zero-residual equivalence (`Max |Delta CF| < 1e-15`, `Delta logL = 0.000000`) across all four candidate hybrid placements on `(HmelRef, Hbes, Hpar, Etal)`.
3. Exact five-port pure-MSC tree-deviance separation on autosomes and Z chromosome `chr21`.
4. Cross-checks across all frozen baseline and Lixiviant workflow tables plus SHA-256 manifest verification.

## Full Baseline Reproduction

```bash
bash fetch_public_data.sh ./public_data
pip install phyde==1.0.2 physquirrel==2.0.1 biopython numpy
python3 run_baseline.py --data-dir ./public_data --out-dir ./baseline_out
```

## Directory Contents

* `verify_hybrid_alias.py` — Zero-dependency Python 3 verifier for the 35-quartet scan, four-cycle tie, five-port Z-`chr21` break, live workflow summary checks, and SHA-256 manifest.
* `fetch_public_data.sh` — Checksum-verified downloader for the `CC0-1.0` *Heliconius* Zenodo mirror (`5039535`).
* `run_baseline.py` — Reproduces `HyDe` v1.0.2, `Squirrel` v2.0.1, Patterson ABBA–BABA block-jackknife, and 50 kb gene-tree quartet concordance factors.
* `summary_tables/` — Sanitized CSV/JSON tables covering all 35 quartets, `HyDe` calls, `Squirrel` subset/stride flips, ABBA–BABA contrasts, live `phylo.network.trees`, `phylo.msc.audit`, and `phylo.network.dna` audits, verified tool versions, Crossref citations, and SHA-256 manifest.
* `figures/` — Self-contained `lixfig.py` dark-plate rendering script (`render.py`), hero (`1600×900`) and four-cycle tie (`1600×1600`) PNGs, path-outlined SVGs, deterministic JSON manifests (`audit == []`), and `figures/README.md`.
* `DATA_PROVENANCE.md` — Full citation, license (`CC0-1.0`), upstream tool versions/URLs, and SHA-256 manifest.
* `AGENTS.md` — Machine-readable contract and decision guide for autonomous research agents.
* `SKILL.md` — Reusable operational playbook for auditing hybrid-leaf identifiability in phylogenomic datasets.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/phylogenetic-network-hybrid-naming-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.network.trees`: https://lixiviant.ai/docs/modules/phylogenetics/network-trees/
  - `phylo.msc.audit`: https://lixiviant.ai/docs/modules/phylogenetics/msc-audit/
  - `phylo.network.dna`: https://lixiviant.ai/docs/modules/phylogenetics/network-dna/
- **Upstream Baseline Tools:** `HyDe` v1.0.2 (`https://github.com/pblischak/HyDe`), `Squirrel` v2.0.1 (`https://github.com/nholtgrefe/squirrel`), `PhyloNetworks.jl` v1.5.0 / `SNaQ.jl` v1.2.1 (`https://github.com/JuliaPhylo/SNaQ.jl`), `PhyloNet` v3.8.5 (`https://github.com/NakhlehLab/PhyloNet`), `MSCquartets` v3.3 (`https://cran.r-project.org/package=MSCquartets`)
- **Primary Dataset & License:** Edelman et al. (2019), Dryad `10.5061/dryad.b7bj832` / Zenodo `5039535` (`https://zenodo.org/records/5039535`, DOI `https://doi.org/10.1126/science.aaw2090`, `CC0-1.0` `https://creativecommons.org/publicdomain/zero/1.0/`)
