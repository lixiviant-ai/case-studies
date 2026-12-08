# Phylogenetics case studies

Which branches are shared by the histories supported by the observations?

- [Two incompatible cancer metastasis histories tie at exact minimum cost L* = 6](crispr-metastasis-route-aliases/): Across 23 multi-organ mouse lung adenocarcinoma clones from Quinn et al. (*Science* 2021; `GSE161363`), Lixiviant's migration audit (`phylo.migration.raw`) shows 12 of 23 clones (52.2%) contain unidentifiable directed organ-to-organ routes at exact minimum cost `L*`, while 11 of 23 certify cleanly with zero aliases. On `m5k_lg70`, pure parallel primary seeding ties a `Liv → RL` cascade at `L* = 6` despite fixed-tree `FitchCount` reporting `n_opt = 1`; conversely, on `m5k_lg83` and `m100k_lg20`, `FitchCount` assigns `1.67` transitions to `M → Liv` and `MS → LL` routes that drop to zero at exact `L*`. [Read the article](https://lixiviant.ai/analyses/crispr-metastasis-route-aliases/).

[Workflow documentation](https://lixiviant.ai/docs/modules/phylogenetics/)
