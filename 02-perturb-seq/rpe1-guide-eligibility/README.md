# Why a single-guide filter drops all 16,815 cells in a Replogle RPE1 Perturb-seq comparison

Requiring exactly one guide removed all 16,815 cells from the three selected groups. Allowing the annotated guide pairs kept every cell, including 23 SLC1A5 cells in GEM group 18. With 207 controls and a minimum of 24 cells on each side, that group could contribute its 55 TFAM cells to the TFAM contrast. It fell one treated cell short for SLC1A5.

![Panel A shows zero cells with a single guide and a stacked bar for all 16,815 cells retained with annotated pairs, including 11,485 controls, 3,455 TFAM and 1,875 SLC1A5. Panel B plots SLC1A5 cell count against GEM group, numbered 1–56. The dashed line marks 24 cells. Filled circles mark 50 qualifying batches and open diamonds mark six below the minimum. The arrow points to group 18, with 207 controls and 23 SLC1A5 cells, one treated cell short.](figures/eligibility.png)

| Readout | Lixiviant Screen | Independent Python |
| --- | ---: | ---: |
| Cells in processed file | 167,119 | 167,119 |
| Eligible controls / TFAM / SLC1A5 with pairs | 11,485 / 3,455 / 1,875 | 11,485 / 3,455 / 1,875 |
| Batches qualifying for TFAM / SLC1A5 | 56 / 50 | 56 / 50 |

In this deposit a non-targeting pair looks like `non-targeting_00953|non-targeting_02376`. The independent analysis checks each guide label against the group assignment before counting cells. It uses every qualifying batch for each target to check the two prespecified expression readouts. The other 150,304 cells belong to groups outside this comparison.

[Article](https://lixiviant.ai/analyses/rpe1-guide-eligibility/) · [Source file, attribution and license](DATA_PROVENANCE.md) · [Reproduce the baseline](baseline/README.md) · [Coverage summary](results/comparison_summary.csv) · [All 56 batches](results/batch_coverage.csv) · [Four expression estimates](results/expression_summary.csv) · [Graphic](figures/README.md) · [Documented Screen inputs](https://lixiviant.ai/docs/modules/perturb-seq/analyze-screen/)
