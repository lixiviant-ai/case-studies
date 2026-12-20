# Agent Guide — KP-Tracer CRISPR Lineage Clade Ambiguity

Machine-readable guide for coding and scientific agents inspecting or extending the KP-Tracer clade-ambiguity companion repository (`07-phylogenetics/kp-tracer-startle-cassiopeia-clade-ambiguity`).

## 1. Zero-Dependency Local Verification (< 0.2 s)

Run before making any downstream claim about `3457_Apc_T4_Fam` (`M15`), `3732_Lkb1_T1` (`C4`, `C5`), `k = 1` conflicts, or conservative Laplace FWER clade bounds:

```bash
python verify_clade_tie.py
```

Exit code `0` confirms identical leaf sets, `k <= 2` on 100% of scars, exact total origins (`29` vs. `29` on `M15`; `97` vs. `97` on `C4`), topological crossing, four-profile `k = 1` conflicts, conservative Laplace FWER bounds (`0/4` on `3457_Apc_T4_Fam`, `2/11` on `3732_Lkb1_T1`), and exact SHA-256 matches against `sha256_manifest.json`.

## 2. Mandatory Denominator & Layer Discipline

Never merge denominators across the two analytical layers:

- **Layer 1 (`outputs/kptracer_14lineage_k2_summary.csv`, `outputs/clade_audit_summary.csv`, `cassiopeia_3_0_0_audit.csv`):** Exact complete-observation `k <= 2` audit across `14` independent lineages (`861` complete cells, `177` unique profiles; `196` across all `15` rows including primary-only subset `3457_Apc_T4`). Optional rates: `122/149` (81.9%) unweighted Startle, `119/149` (79.9%) prior-weighted Startle, `119/149` (79.9%) Cassiopeia greedy, `44/57` (77.2%) consensus. Note that `Cassiopeia 3.0.0` removed `MaxCutGreedySolver` and that `3732_Lkb1_T1` `C4` (`97` vs. `97`) is a `k <= 2`-constrained tie (unbounded minimum `74`, `k = 3`).
- **Layer 2 (`scar_audit_*.csv`, `scar_audit_controls_and_focals.json`):** Live `phylo.lineage.scar` empirical-prior runs (`3–1,024` rows, `<= 8 MiB`, Bonferroni FWER `<= 0.05`) across `77` complete, `81` dropout-preserving unique-profile, and `65` raw single-cell matrices. Always report conservative Laplace priors and Yang et al. supplied priors side-by-side (`3457_Apc_T4_Fam` raw 430×9: Laplace locks only the 40-cell minor lineage; supplied priors lock both 390-cell and 40-cell lineages; both leave `M15` open).

## 3. Public Lixiviant Workflows

Use `https://api.lixiviant.ai` or `@lixiviant/mcp` to request deterministic upfront quotes and submit runs on user-supplied CRISPR matrices:

- **`phylo.lineage.scar`** (primary workflow — CRISPR scar lineages with empirical priors, native `-1` dropout support, and `(C, D)` clade intervals for 3 to 1,024 cells): https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
- **`phylo.lineage.cassette`** (physical multi-site Cas9 cassette excisions, 3 to 384 cells): https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
- **`phylo.migration`** (downstream organ metastasis parsimony accepting `(C, D)` clade intervals or Newick trees): https://lixiviant.ai/docs/modules/phylogenetics/migration/

Check `DATA_PROVENANCE.md` before redistributing third-party files; raw Zenodo `5847462` archives are retrieved on demand by `fetch_and_prepare.py` with SHA-256 verification.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/kp-tracer-startle-cassiopeia-clade-ambiguity/
- **Lixiviant Workflows:**
  - `phylo.lineage.scar`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-scar/
  - `phylo.lineage.cassette`: https://lixiviant.ai/docs/modules/phylogenetics/lineage-cassette/
  - `phylo.migration`: https://lixiviant.ai/docs/modules/phylogenetics/migration/
- **Upstream Baseline Tools:** `Startle` v1.1.0 / `e247f346` (https://github.com/raphael-group/startle), `Cassiopeia` 3.0.0 & 2.1.0 (https://github.com/YosefLab/Cassiopeia, https://pypi.org/project/cassiopeia-lineage/)
- **Primary Dataset & License:** Yang et al. (*Cell* 2022), `GSE191015` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191015), `PRJNA790051` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA790051), Zenodo `5847462` (https://zenodo.org/records/5847462, DOI https://doi.org/10.1016/j.cell.2022.04.015, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
