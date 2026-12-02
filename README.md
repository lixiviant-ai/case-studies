# Lixiviant case studies

Reproducible comparisons of bioinformatics workflows. Each published study pairs a scientific question with a public dataset, a baseline analysis and a table readers can check. The first study examines [guide eligibility in RPE1 Perturb-seq](02-perturb-seq/rpe1-guide-eligibility/).

## Module index

These are questions the workflows can address. The module links lead to their documentation.

| Module folder | Example question | Workflow documentation |
| --- | --- | --- |
| [Proteomics](01-proteomics/) | Which protein groups survive the export filters, and how do missing measurements affect the comparison? | [Proteomics workflows](https://lixiviant.ai/docs/modules/proteomics/) |
| [Perturb-Seq](02-perturb-seq/) | How many cells remain eligible when the guide assignment rule changes? | [Perturb-Seq workflows](https://lixiviant.ai/docs/modules/perturb-seq/) |
| [Expression](03-expression/) | How much confidence can a paired expression study support with the donors available? | [Expression workflows](https://lixiviant.ai/docs/modules/expression/) |
| [Functional enrichment](04-functional-enrichment/) | Which pathway findings hold across plausible gene mappings? | [Functional enrichment workflows](https://lixiviant.ai/docs/modules/functional/) |
| [Variant](05-variant/) | Do two callsets describe the same change using different VCF records? | [Variant workflows](https://lixiviant.ai/docs/modules/variant/) |
| [Epigenomics](06-epigenomics/) | Which pathway findings depend on how enhancers are assigned to genes? | [Epigenomics workflows](https://lixiviant.ai/docs/modules/epigenomics/) |
| [Phylogenetics](07-phylogenetics/) | Which branches are shared by the histories supported by the observations? | [Phylogenetics workflows](https://lixiviant.ai/docs/modules/phylogenetics/) |
| [Quantitative systems biology](08-quantitative-systems-biology/) | Which features of a reaction-network model survive a proposed reduction? | [Quantitative systems biology workflows](https://lixiviant.ai/docs/modules/systems-biology/) |
| [Metabolomics](09-metabolomics/) | Does the direction of an LC–MS change hold across the calibration range? | [Metabolomics workflows](https://lixiviant.ai/docs/modules/metabolomics/) |
| [Sequence](10-sequence/) | Where do the reads support more than one alignment or phase? | [Sequence workflows](https://lixiviant.ai/docs/modules/sequence/) |
| [Construct design](11-construct-design/) | Which rows of a supplied sequence table satisfy the declared quality checks? | [Construct design workflows](https://lixiviant.ai/docs/modules/construct/) |

## Reproduce a study

Start with its README for the finding and its limits. `DATA_PROVENANCE.md` identifies the exact files, permissions and input transformations. The `baseline/` directory contains the comparison command and package versions. The public workflow settings, comparison table and figure sit beside it. [API quickstart](https://lixiviant.ai/docs/quickstart/)

The [MIT license](LICENSE) covers the repository’s original scripts and their usage documentation. Dataset and third-party material rights are recorded separately with each study. Cite the original authors when reusing their work.

[Lixiviant Analyses](https://lixiviant.ai/analyses/) · [Study template](_template/) · [Contributing](CONTRIBUTING.md) · [Corrections](mailto:contact@lixiviant.ai)
