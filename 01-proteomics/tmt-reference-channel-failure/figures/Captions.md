# Figures for TMT Reference Channel Failure

Both dark-plate figures are rendered deterministically from `../results/*.csv` and `../tables/*` using `render_figures.py` and the bundled `lixfig.py` theme module (symmetric 72 px canvas margins, `audit == []`, path-outlined SVG exports, and SHA-256 input manifests).

## Figure 1: Simulated TMT reference omissions and unadjusted feasible ranges (Hero, 1600x900)

[Dark PNG](tmt-reference-audit-hero.png) · [Dark SVG](tmt-reference-audit-hero.svg) · [Manifest](tmt-reference-audit-hero.json) · [Sensitivity](../results/sensitivity.csv) · [Local audit summary](../tables/audit_workflow_verification.csv)

**Caption.** 20 of 400 omission tests moved 11 of 100 comparisons by more than 0.10 log2 (Panel A). At ±0.03 per sound reference (Panel B), the two-reference estimate for Q9UGP8 (+0.094) falls outside both permitted ranges, while allowing two possible faults gives Q9Y450 three separate ranges. P04406 stays positive on the unadjusted scale (span 0.127 log2). All examples use the unadjusted reference summaries from ten MSstatsTMT teaching proteins, and all omissions were simulated.

**Alt text.** Simulated omissions in ten proteins. Of 100 comparisons, 79, 36, 11 and 0 moved by more than 0.025, 0.05, 0.10 and 0.20 log2. The unadjusted ranges use ±0.03 per sound reference. With one possible bad copy, Q9UGP8's estimate lies between two ranges, Q9Y450 has no compatible range and P04406 stays positive. Allowing two errors gives Q9Y450 three ranges.

## Figure 2: Hypothetical 5-plex TMT10 capacity and separated spare-channel price menu (Square, 1600x1600)

[Dark PNG](tmt-reference-design-square.png) · [Dark SVG](tmt-reference-design-square.svg) · [Manifest](tmt-reference-design-square.json) · [Capacity](../results/capacity.csv) · [Price frontier](../results/price_frontier.csv) · [Local design summary](../tables/design_workflow_verification.csv)

**Caption.** In five hypothetical TMT10 plexes, protecting only A-B against one identified loss leaves 43 non-reference positions, whereas covering every pair leaves 40 (Panel A). On the one-spare menu (Panel B), the identified-loss price rises from 3 to 9 illustrative units as the span target tightens from 0.12 to 0.08 log2, and no one-spare layout passes at 0.06. A separate four-spare standard-only plan (6 units) covers an unidentified error at 0.12. Real designs need independent error bounds and actual costs.

**Alt text.** Five hypothetical TMT10 plexes have 45 non-reference positions initially. Protecting A-B alone versus all pairs leaves 43 versus 40 after allowing one identified loss, or 41 versus 35 for one unidentified error. With one spare per plex, identified-loss protection costs 3 units at a 0.12 log2 span and 9 at 0.08. A separate six-unit plan for an unidentified error needs four spares. Prices and bounds are illustrative.

**Attribution.** Primary teaching data come from [MSstatsTMT 2.22.0](https://github.com/bioc/MSstatsTMT/blob/f19cc088e979b3b8d4b657de60778f9266055466/DESCRIPTION) (`data/input.pd.rda`, [Artistic-2.0](https://opensource.org/license/artistic-2-0)), derived from [Huang et al. (2020)](https://doi.org/10.1074/mcp.RA120.002105) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Internal reference scaling follows [Plubell et al. (2017)](https://doi.org/10.1074/mcp.M116.065524) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Upstream MassIVE deposits `MSV000084264` / `PXD015258` and `MSV000084266` / `PXD015261` ([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)) provide provenance only.
