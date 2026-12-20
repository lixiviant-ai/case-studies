# Data Provenance — Enhancer-to-Gene Pathway Mirages (K562 ENCODE-rE2G)

All biological observations in this companion directory derive exclusively from public, peer-reviewed genomic resources with open redistribution licenses. No private, proprietary, or clinical data are included.

## 1. Primary Public Source Datasets

1. **ENCODE-rE2G K562 CRISPRi Benchmark**
   - **File:** `EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz` (`996,546` bytes, SHA-256 `9eddfe18f6797ba33db8ba7e75378cc6af6b79cbb83f62d470c6e0cefed79405`)
   - **Source:** [`EngreitzLab/CRISPR_comparison`](https://github.com/EngreitzLab/CRISPR_comparison) (`v1.0.0`, commit `f28cc07ec250`), ENCODE Portal accession [`ENCSR998YDI`](https://www.encodeproject.org/annotations/ENCSR998YDI/) (GRCh38).
   - **License:** [MIT](https://opensource.org/license/mit) (repository) / [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (publication).
   - **Citation:** Gschwind, A. R., Mualim, K. S., Karbalayghareh, A., et al. An encyclopedia of human enhancer–gene regulatory interactions. *Nature* **657**, 179–190 (2026). [doi:10.1038/s41586-026-10781-4](https://doi.org/10.1038/s41586-026-10781-4).
   - **Scope & Zero-Leakage Handling:** 10,356 physically tested K562 enhancer-gene pairs across 3,941 enhancers and 2,113 expressed genes (471 regulated, 9,885 negative). All files in `inputs/` were constructed strictly from genomic coordinates, TSS distances, and unsupervised ABC scores before inspecting `Regulated`, `Significant`, `EffectSize`, or `pValueAdjusted`.

2. **Unsupervised K562 Activity-by-Contact (ABC) Scores**
   - **File:** `abc.scores.tsv.gz` (`243,068` bytes, SHA-256 `79360dcb527022150e7a55eea4c9c430368211e55c45f930389c60981d4d3b53`)
   - **Source:** [`cthe4801/e2gscore`](https://github.com/cthe4801/e2gscore) (`v0.1.0`, commit `65f6f556a4c3`), implementing [ABC v1.1.2](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction) ([MIT](https://opensource.org/license/mit)).
   - **Citation:** Fulco, C. P., Nasser, J., Jones, T. R., et al. Activity-by-contact model of enhancer–promoter regulation from thousands of CRISPR perturbations. *Nature Genetics* **51**, 1664–1669 (2019). [doi:10.1038/s41588-019-0538-0](https://doi.org/10.1038/s41588-019-0538-0).
   - **Coverage:** Matched 10,353 of 10,356 benchmark pairs (99.97%) on exact GRCh38 enhancer coordinates and Ensembl gene IDs without CRISPRi training labels.

3. **Reactome Human Pathways (Release 99 & Release 98)**
   - **Release 99 (primary):** `ReactomePathways_current.gmt` (`1,048,701` bytes, SHA-256 `f017ebad3ddbf801b5abba06cb16b7339120415022332d0581c108ec90cac31b`), downloaded from [Reactome](https://reactome.org/download-data) ([CC0 1.0 Public Domain](https://creativecommons.org/publicdomain/zero/1.0/)). Filtered to 655 pathways containing 10 to 500 genes in the 2,113-gene K562 universe (`inputs/reactome_r99_655.gmt`). Citation: Ragueneau, E., Gong, C., Sinquin, P., et al. The Reactome Knowledgebase 2026. *Nucleic Acids Research* **54**, D673–D681 (2026). [doi:10.1093/nar/gkaf1223](https://doi.org/10.1093/nar/gkaf1223).
   - **Release 98 (frozen parity baseline):** `ReactomePathways_R98.gmt` (`1,039,264` bytes, SHA-256 `a9feaa3ae9bbb746422cba77a669813de627fb15b7d7478b67c8d57020ec26ae`), filtered to 650 pathways in the 2,113-gene K562 universe (`inputs/reactome_r98_650.gmt`). Citation: Milacic, M., Beavers, D., Conley, P., et al. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research* **52**, D672–D678 (2024). [doi:10.1093/nar/gkad1025](https://doi.org/10.1093/nar/gkad1025).

## 2. Companion Artifact SHA-256 Inventory

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `verify_e2g_audit.py` | 11,949 | `161aebba444576f0d046c069ecdb40088f83082355b669a7a6e9a51adc746d6d` |
| `run_e2g_pathway_baseline.py` | 5,231 | `e5417861708e1a08339fac0f31e0202172a41898aac5ae365ddd3a85f1c509a3` |
| `inputs/links.tsv` | 102,829 | `b0a4e2d28d0a0819cbfea7c5524163f2c5fe80a8ae327449b0f5ebeb6ac69069` |
| `inputs/query_enhancers.tsv` | 22,042 | `2f6d7a7e2bd4073ce728d6f4854b4b8783f78255648f215cfd9637188594571c` |
| `inputs/universe.tsv` | 13,214 | `6cbd567cfbdb6a125dfefc2ef855cd74c5f7b934ef32b244baa46e8badc7272e` |
| `inputs/reactome_r99_655.gmt` | 183,601 | `f46b27da4b01743948b5a27a106f0ee24a0a6635d61b62e0b6a47c89ec7f0721` |
| `inputs/reactome_r98_650.gmt` | 182,710 | `b74218610e848b0d201022a36da3769f049cade90b0cc6ae1d68f7fe8ed8b758` |
| `inputs/reactome_audit_panel_13.gmt` | 5,259 | `4f96b44bb963ab3b894ebbed27540db97684383e61d61c1d72fc285e69e06cb7` |
| `inputs/boundary_ntrk_pass_links.tsv` | 1,270 | `81b351e53d60dfd4fece02ac467578f056283c22369631a5b5c3e254aab1f6a4` |
| `inputs/boundary_ntrk_fail_links.tsv` | 7,621 | `29aed3c2b474d2617176104b10f306037efa28d56bdb1135f4bca95d813e5036` |
| `inputs/boundary_megakaryocyte_pass_links.tsv` | 1,297 | `a41809679f7369afd212b5bdf19aa77c754e6fba28f614e41485db7cf5975141` |
| `inputs/boundary_megakaryocyte_fail_links.tsv` | 7,593 | `92ad49c4dcac75b5984f34ecdcd62bd587b061d555b2666e4150dbf82ec299c0` |
| `inputs/boundary_signal_transduction_pass_links.tsv` | 2,552 | `138aa27d5c332c0d1004e728f0f7504b22b6b9b6d9678e833fe8a10d7c24ffa2` |
| `inputs/boundary_signal_transduction_fail_links.tsv` | 6,485 | `36c618dbf433d71069706c238ac11b9f0609394e112c3972076fbedbcc2f781a` |
| `results_sanitized/pathway_e2g_comparison_summary.csv` | 6,685 | `83fa966d383062958ed72288940f78c3f50badd62671ff40e29b609a239e634a` |
| `results_sanitized/baseline_r98_r99_comparison.csv` | 4,985 | `b62a8c8e80fb8d745374b8e0abceb42c2c2118c9205ba4c58805ab23a870f679` |
| `results_sanitized/full_catalogue_r99_655_audit.csv` | 132,519 | `2a12bd700a287086cae1550edd2cbceafb2cb8ff889f207b3df2f840fbaaa6f2` |
| `results_sanitized/controls_and_modes_summary.csv` | 4,834 | `06ecbec166609b874e2e2eac7cdc256ad64ba8e6d0503c5c7be1d93850512f7e` |
| `results_sanitized/enhancer_skipping_ledger.csv` | 31,918 | `565ae236f03968a343a816bfef6f5affd112e155838acca54a7401bdb9b5470b` |
| `results_sanitized/minimal_curation_resolution.csv` | 10,300 | `7774b731420b89b3e46e0e648380588b70401127419003e8d92435848df18c5f` |
| `figures/e2g-pathway-audit-hero.png` | 192,704 | `7a3728a82e6801f65e16e3b58e432ea1fca13b541e75f8cb1145c2ba37a74571` |
| `figures/e2g-pathway-audit-hero.svg` | 187,358 | `b7f19249ef01a1be6d1a95ee397a3dd9d15a9cb13e55d8c3412cac7c0d6b7d0e` |
| `figures/e2g-pathway-audit-hero.json` | 2,806 | `842a5bddcdfe091a570f5a02d3af18a599b0726b1e5de2e977f01c995a1ba984` |
| `figures/e2g-enhancer-skipping-locus.png` | 309,652 | `978adc66a42ad73d2736fec860f42ced5db03a2c5cb9e5d71d0711bae199787e` |
| `figures/e2g-enhancer-skipping-locus.svg` | 245,827 | `c6a784d9d39cf4ebfa7d45fa9ae05b6fde038d31ec27d0fb60cebe8b83e1f9bd` |
| `figures/e2g-enhancer-skipping-locus.json` | 2,901 | `9ee020b5c0388133457c8ef9245f0af2ab92f123cb9e88ac8a48c92382a3d399` |
| `figures/render_figures.py` | 26,994 | `8dce76000b5c5894eacf048544e85f392a52011711ac2a8efb28b05ce688db25` |
| `figures/lixfig.py` | 20,047 | `b1203538875143dc5a4e1529a0d320190168d677fce2882441ee8d9c0571e9b1` |

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/enhancer-to-gene-pathway-mirages/
- **Lixiviant Workflows:**
  - `epigenomics.e2g.robustness-audit.v1`: https://lixiviant.ai/docs/modules/epigenomics/e2g-robustness-audit/
- **Upstream Baseline Tools:** `ChIPseeker` v1.50.0 (`https://bioconductor.org/packages/release/bioc/html/ChIPseeker.html`), `Signac` v1.17.1 (`https://cran.r-project.org/package=Signac`), `HOMER` v5.1 (`http://homer.ucsd.edu/homer/`), `ABC-Enhancer-Gene-Prediction` v1.1.2 (`https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction`)
- **Primary Dataset & License:** Gschwind et al. (*Nature* 657, 179–190, 2026), `ENCSR998YDI` (`https://www.encodeproject.org/annotations/ENCSR998YDI/`, `EngreitzLab/CRISPR_comparison` v1.0.0 `https://github.com/EngreitzLab/CRISPR_comparison`, DOI `https://doi.org/10.1038/s41586-026-10781-4`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/` / MIT `https://opensource.org/license/mit`); `cthe4801/e2gscore` v0.1.0 (`https://github.com/cthe4801/e2gscore`, MIT); Reactome Release 99 & 98 (`https://reactome.org/download-data`, CC0 1.0 `https://creativecommons.org/publicdomain/zero/1.0/`)
