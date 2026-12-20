---
name: crispr-metastasis-route-alias-audit
description: Audit single-cell CRISPR-Cas9 metastasis lineage trees for equal-parsimony route aliases, binary polytomy refinements, fixed-tree FitchCount/pycea discrepancies, and raw Cas9 scar cross-organ clade support.
---

# CRISPR Metastasis Route-Alias Audit Checklist

Use this skill whenever a single-cell CRISPR-Cas9 lineage tracing study (e.g., `Cassiopeia`, `pycea`, `Startle`, or `MACHINA`) infers inter-organ cancer migration routes, metastatic cascades, or primary-tumor reseeding arrows from reconstructed clone trees.

## Step-by-Step Procedure

1. **Declare anatomical site resolution and root anchoring upfront:**
   Document the exact anatomical grouping (e.g., Quinn et al.'s `Sample2` 4-site grouping `LL/Liv/M/RL` vs. `sampleID` 6-site dissection `LL/Liv/M1/M2/RE/RW`) and anchor the biological primary tumor site (`LL`). Check whether finer anatomical splitting expands route aliasing (on `m5k_lg97`, `Sample2` yields `3` forced and `0` aliased edges at `L* = 6`, whereas 6-site `sampleID` drops forced edges to `1` and opens `15` aliased edges at `L* = 10`).
2. **Audit exact minimum-parsimony route identifiability across binary polytomy refinements (`phylo.migration`):**
   Submit raw Newick clone trees (`<= 5,000` raw cells contracting losslessly to `<= 128` monochrome clades, `2` to `12` organs) and cell-to-organ labels to `phylo.migration` (`https://lixiviant.ai/docs/modules/phylogenetics/migration/`) at `budget_delta = 0` (`L*`) and `budget_delta = 1` (`L* + 1`). Track clones hitting partial-edge work limits separately from all-edges-decided clones (in `GSE161363`, `68` of `74` `5k + 100k` clones resolve all directed edges; `6` are partial-edge bounded) and account explicitly for the `+1` unsampled-primary cost when zero primary-site leaves are sampled (`tree_migration_edges_L_star + 1 = L*`).
3. **Compare against fixed-polytomy baselines with full convention parity:**
   Run `pycea-lineage` v0.4.0 (`pycea.tl.fitch_count`) alongside exact unanchored and primary-anchored Sankoff parsimony. Divide raw `pycea` off-diagonal sums by solution count to inspect per-solution means, note where binary-Fitch downpass diverges on multifurcating polytomies (`m5k_lg47` `L = 4` vs. exact `3`; `m5k_lg70` `10` solutions vs. `6`), and flag any fixed-tree arrow with high fractional weight (`M -> Liv = 1.67` on `m5k_lg83`, `MS -> LL = 1.67` on `m100k_lg20`) that drops to `0` at exact `L*`.
4. **Cross-check upstream Cas9 character matrices (`phylo.lineage.scar`):**
   Submit raw uncontracted Cas9 scar tables (`3` to `1,024` cells) to `phylo.lineage.scar` (`https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/`, `alpha = 0.05`, `min_clade_size = 2`). Separate intra-organ from cross-organ scar-supported clade intervals (`m5k_lg70` recovers `7/44` intra-organ intervals and `0` cross-organ; `m5k_lg95` recovers `8/42` intra-organ and `0` cross-organ) and inspect four-cell single-gain homoplasy quartets (`11`, `10`, `01`, `00`) before treating upstream clades as error-free.
5. **Verify positive and negative controls before biological interpretation:**
   Confirm zero-alias positive controls (binary `m5k_lg97`, `m5k_lg99`, and large `241`-cell `m5k_lg23` with `6` forced and `0` aliased edges), pure-primary negative controls (`m100k_lg16`, `L* = 3`, `0` aliases at both `L*` and `L* + 1`; synthetic pure-primary null `L* = 2`), and scar controls (synthetic scarred positive `1/2`, synthetic unscarred null `0/1`). Restrict downstream metastasis-driver differential expression tests to forced edges and zero-alias clones.

## Reference Verification Script

Run `python verify_metastasis_aliases.py` inside `07-phylogenetics/crispr-metastasis-route-aliases` (`<0.1s`, Python 3 standard library only) to independently verify all `7` competing optimal binary-refinement pairs, fixed-polytomy FitchCount/`pycea` 0.4.0 parity, all `74 + 8 = 82` cohort cost invariants and denominators, controls, scar counts, and all `6/6` focal four-cell homoplasy quartets.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/
- **Lixiviant Workflows:**
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **Upstream Baseline Tools:** `pycea` (`pycea-lineage`) v0.4.0 (`https://github.com/YosefLab/pycea`, `https://pypi.org/project/pycea-lineage/`), `Cassiopeia` (`cassiopeia-lineage`) v3.0.0 (`https://github.com/YosefLab/Cassiopeia`, `https://pypi.org/project/cassiopeia-lineage/`), `MACHINA` `ac71282ffe` (`https://github.com/raphael-group/machina`), `Startle` v1.1.0 (`https://github.com/raphael-group/startle`)
- **Primary Dataset & License:** Quinn et al. (*Science*, 2021), `GSE161363` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161363`, `GSM4905334`–`GSM4905342`; Zenodo `4243162` `https://zenodo.org/records/4243162`, DOI `https://doi.org/10.1126/science.abc1944` and `https://doi.org/10.5281/zenodo.4243162`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
