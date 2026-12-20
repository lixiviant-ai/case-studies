# Figures — Phylogenetic Network Hybrid Naming Ambiguity

Both figures are rendered directly from the frozen sanitized CSV tables in `../summary_tables/` using `lixfig.py` (`plate` theme, opaque `#060607` ground, Source Serif 4 + Inter typography, `audit == []`, path-outlined SVG, deterministic manifests).

## Files

| Figure | Dimensions | Panels & Source Tables |
| :--- | :---: | :--- |
| `phylogenetic-network-hybrid-naming-ambiguity-hero.png` (+ `.svg`, `.json`) | `1600×900` | **Panel A:** Six-species hybrid call matrix (`Hpar`, `Hnum`, `Hbes`, `HmelRef`, `Htim`, `Hcyd`) drawn from `../summary_tables/hyde_significant_triplets.csv` (`partition`, `called_hybrid`), `../summary_tables/squirrel_hybrid_flips.csv` (`subset_id`, `partition_sampling`, `called_hybrid`), and `../summary_tables/lixiviant_network_trees_audit.csv` (`A1_trees_auto_7tax_9355`, `locked_scaffold_cuts`). **Panel B (top):** Autosomal four-cycle quartet concordance factors on `(HmelRef, Hbes, Hpar, Etal)` from `../summary_tables/quartet_counts_exact_35.csv` (`auto_count_01_23`, `auto_count_02_13`, `auto_count_03_12`). **Panel B (bottom):** Five-port (`+Hnum`) Z-chromosome `chr21` pure-MSC tree deviances computed directly from `../summary_tables/quartet_counts_exact_35.csv` (`z_count_*`). |
| `phylogenetic-network-hybrid-naming-ambiguity-four-cycle-tie.png` (+ `.svg`, `.json`) | `1600×1600` | **Panels A & B:** Analytical four-cycle networks (`Hpar` hybrid vs. `Hbes` hybrid) parameterized directly from `../summary_tables/quartet_counts_exact_35.csv` (`HmelRef,Hbes,Hpar,Etal` autosomal counts: `1486`, `2881`, `4988`; `t = 0.741211`, `gamma = 0.284868`, `logL = -9,263.98`). **Panel C:** Paired autosomal (`n = 9,355`) vs. Z-chromosome `chr21` (`n = 481`) split shares against the `50%` majority threshold for `(HmelRef, Hpar | Hbes, Etal)` (`30.8%` to `51.1%`) and Drop-`Hpar` `(HmelRef, Etal | Hbes, Hnum)` (`59.4%` to `83.0%`, deviance `0.05`), plus the `7/7` flip summary across all `35` quartets. |

## Re-rendering Locally

```bash
# Optional: point LIXIVIANT_FONT_DIR at a local folder containing static Inter & Source Serif 4 fonts
python3 render.py
```

No third-party font binaries or preview images are committed to this repository.
