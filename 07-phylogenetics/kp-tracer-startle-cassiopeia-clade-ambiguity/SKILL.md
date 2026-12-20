---
name: kptracer-scar-clade-audit
description: Audit single-cell CRISPR-Cas9 scar lineage trees for forced vs. unforced clades using local zero-dependency checks and live Lixiviant phylo.lineage.scar workflows.
---

# Skill: Auditing CRISPR-Cas9 Scar Lineages for Clade Ambiguity

Use this workflow when evaluating single-cell CRISPR-Cas9 indel barcode matrices (e.g., KP-Tracer, intBC/Cas9 arrays) before running downstream clonal fitness, cell-state plasticity, or metastasis seeding analyses on point-estimate trees from `Startle` or `Cassiopeia`.

## Step 1: Screen Strict Single-Gain Compatibility (`k = 1`)

Before assuming rare homoplasy, check whether pairs of `(site, nonzero scar state)` exhibit all four binary combinations (`00`, `10`, `01`, `11`). On KP-Tracer (`GSE191015`), all 85/85 full-cell tumor matrices fail `k = 1`, establishing that multi-origin scarring (`k >= 2`) must be accounted for.

## Step 2: Check Local Counterexample Ties (`verify_clade_tie.py`)

Verify the bundled KP-Tracer ties (`3457_Apc_T4_Fam` `M15` at 29 origins / 59.0861 prior-weighted; `3732_Lkb1_T1` `C4` and `C5`), four-profile `k = 1` conflicts, and conservative Laplace FWER bounds locally with zero external dependencies:

```bash
python verify_clade_tie.py
```

To test a custom candidate clade split between two Newick trees under `<= 2` irreversible origins per scar state:

```bash
python verify_clade_tie.py --matrix M.csv --tree-a A.nwk --tree-b B.nwk --clade Q.txt --max-origins 2
```

## Step 3: Run Live Empirical-Prior Clade Intervals (`phylo.lineage.scar`)

For real matrices containing `-1` dropouts or `k >= 3` homoplasy (3 to 1,024 cells, raw table up to 8 MiB), submit your scar table to **`phylo.lineage.scar`** (https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/) via `https://api.lixiviant.ai` or `@lixiviant/mcp`:

1. **Run conservative Laplace priors first** (zero external calibration assumption) at declared `alpha` (e.g., `0.05`).
2. **Compare against site-specific empirical priors** if calibrated allele probabilities (`*_priors.pkl`) are available, reporting both side-by-side and inspecting crossing conflicts.
3. **Run a column-permuted negative control** (shuffling scar columns independently) to confirm 0% false positives on your matrix dimensions and missingness profile.
4. **Restrict downstream comparisons** (plasticity, fitness, organ transitions) to locked clades; for organ-to-organ seeding, pass the returned `(C, D)` clade intervals directly into **`phylo.migration`** (https://lixiviant.ai/docs/modules/phylogenetics/migration/). For physical multi-site spanning excisions on linked Cas9 arrays, use **`phylo.lineage.cassette`** (https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/).

## Step 4: Match Baseline Solver Versions Fairly

When benchmarking against open-source tree builders, run matched deduplicated matrices with current releases—[`Startle v1.1.0`](https://github.com/raphael-group/startle) (`e247f346`, unweighted and prior-weighted) and [`Cassiopeia 3.0.0`](https://github.com/YosefLab/Cassiopeia) (`cas.solver.greedy` and `cas.solver.nj`, noting `MaxCutGreedySolver` was removed in 3.0.0)—using `run_baselines.py`.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
- **Upstream Baseline Tools:** `Startle` v1.1.0 / `e247f346` (https://github.com/raphael-group/startle), `Cassiopeia` 3.0.0 & 2.1.0 (https://github.com/YosefLab/Cassiopeia, https://pypi.org/project/cassiopeia-lineage/)
- **Primary Dataset & License:** Yang et al. (*Cell* 2022), `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015), `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051), Zenodo `5847462` (https://zenodo.org/records/5847462, DOI https://doi.org/10.1016/j.cell.2022.04.015, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
