# AGENTS.md: Automated Verification and Workflow Guide (`tmt-reference-channel-failure`)

This guide supplies coding agents and scientific assistants with offline verification commands, locked denominators, strict four-layer evidence boundaries, and public Lixiviant proteomics workflow documentation for *If a TMT reference channel fails, which comparisons can we keep?*.

## Locked Study Scope & Denominators

1. **Layer 1: Teaching Omissions & Loading Sensitivity (`results/`, `tables/irs_*`):**
   - **Source:** Pinned Bioconductor MSstatsTMT 2.22.0 `data/input.pd.rda` (commit `f19cc088e979b3b8d4b657de60778f9266055466`, Artistic-2.0, SHA-256 `3803ec126bb93dc050c81991862817f4de11fec5bb1d5f80c907169367b51e16`; omitted from companion and fetched on demand via `pilot.py --fetch`). Observed counts are 20,360 rows (help file lists 20,110), 180 missing or non-positive cells (40 in references), and 1,968 complete ten-channel feature groups out of 2,036 (68 excluded) across ten teaching proteins, five TMT10 mixtures (M1–M5), and 15 technical runs.
   - **Omission shifts (0.025 / 0.05 / 0.10 / 0.20 log2):** 79 / 36 / 11 / 0 of 100 overlapping comparisons (216 / 92 / 20 / 0 of 400 omission tests; 600 non-endpoint controls shift by 0.0). Sign changes occur at least once in 42 of 100 comparisons (1 of 29 starting outside ±0.10). All 20 movements exceeding 0.10 trace to 3 of 50 protein-mixture groups (Q9UGP8 M1; Q9Y450 M2, M3). Feature-support filtering leaves 6 of 93 above 0.10 at >=2 complete groups/run and 0 of 76 at >=5 (removing 24 pairs without resolving them).
   - **Duplicate reference gaps (±0.03 / 0.05 / 0.10 / 0.15 log2):** 23 / 12 / 3 / 0 of 50 unadjusted groups exceed twice the bound (top 3 gaps: 0.2340 in Q9UGP8 M1, 0.2167 in Q9Y450 M2, 0.2205 in Q9Y450 M3).
   - **Matched Plubell IRS & run-level channel-total equalization (`irs_baseline_check.py`):** Subtracting two log2 mixture summaries cancels the common 15-run geometric target algebraically under matched preprocessing (max |diff| = 6.20e-15). Equalizing channel totals across the ten teaching proteins within each run keeps the same 11 of 100 comparisons above 0.10 (16 of 400 omission tests; 46 of 100 comparisons changed sign at least once) and raises ±0.03 duplicate gaps from 23 of 50 to 24 of 50 (channel totals sum over ten proteins, not a full proteome).
   - **Focal pairs:** Q9UGP8 M1 minus M4 (+0.0936 intact, −0.0148 omitting M1-126, +0.2192 omitting M1-131); Q9Y450 M2 minus M3 (+0.1160 intact, +0.2148 omitting M3-126, −0.0056 omitting M3-131; M2 runs have 1, 1, 2 complete groups); P04406 M1 minus M3 (+0.1216 intact unadjusted, all-4 range +0.1094 to +0.1336, >=28 complete groups/run; +0.0312 after within-run channel-total equalization).
2. **Layer 2: Hypothetical 5-Plex Planning & Separated Price Menus (`design.py`, `results/capacity.csv`, `results/price_frontier.csv`, `results/price_menu.csv`):**
   - Illustrative 5-plex TMT10 exercise (50 channels, ±0.03 log2/ref, 0.12 span; no real facility quotes or validated lab bounds): protecting A–B only uses 5 / 7 / 9 references (45 / 43 / 41 non-ref positions; 5 / 5 / 6 min plexes for 43 positions; 9 original pairs uncovered) vs. all 10 pairs using 5 / 10 / 15 references (45 / 40 / 35 non-ref; 5 / 6 / 7 min plexes). Total references at expanded 43-position capacity are 7, 12, 10, and 21 across the four non-baseline rows.
   - Separate 1-spare A/B menu (1 baseline ±0.03 ref/plex; Std ±0.03 costs 1 in A, 2 in B; Tighter ±0.01 costs 4 in A, 5 in B). The no-loss frontier is 0 / 4 / 9 / 9 units at 0.12 / 0.08 / 0.06 / 0.04 log2. Under 1 identified loss, costs are 3 units at 0.12, 9 units at 0.08, and no eligible 1-spare layout at 0.06 or 0.04 (1 Tighter + 1 Std costs 6 units and still yields 0.12).
3. **Layer 3: Saved Offline Local Verification (`tables/audit_workflow_verification.csv`, `tables/design_workflow_verification.csv`):**
   - 19 local `proteomics.plex-reference-audit.v1` checks (including two run-level sample-loading checks on P04406) and 23 local `proteomics.plex-reference-design.v1` checks matched independent arithmetic 100% (executed locally with no external API job, quote, or charge).
   - At ±0.03 per three-run reference summary (sample measurements fixed; k covers the four physical references in one comparison), Q9UGP8 M1–M4 at k = 1 splits into [−0.069, +0.036] and [+0.165, +0.271] (zero lies in the first piece; intact +0.094 and descriptive midpoint +0.101 fall in the gap). Q9Y450 M2–M3 is incompatible at k = 0 and k = 1 (empty, no midpoint or width) and forms three ranges excluding zero at k = 2 ([−0.167, −0.047], [+0.050, +0.174], [+0.270, +0.390]; its narrow ±0.12, k = 0 interval [+0.090, +0.133] assumes neither copy is corrupted).
   - P04406 M1–M3 stays positive under the unadjusted check at k = 0 ([+0.082, +0.161]) and k = 1 ([+0.058, +0.185], span 0.127 > 0.12). After within-run channel-total equalization, the estimate drops from +0.122 to +0.031, with [−0.021, +0.083] at k = 0 and [−0.035, +0.097] at k = 1; both adjusted ranges include zero.
   - Local design checks confirm that with 1 unidentified error, no layout allowing at most one spare per plex can guarantee a finite worst-case span (even though observed readings can still give a finite range, as in Q9UGP8). A separate 4-spare standard-only plan (2 in A and 2 in B, 6 units) meets 0.12; with up to two standard spares per plex and no tighter options, neither 0.08 nor 0.06 is achievable.
4. **Layer 4: Public Self-Service Specs & Upstream Provenance:**
   - `proteomics.plex-reference-audit.v1` (5 credits), `proteomics.plex-reference-design.v1` (5 credits), `proteomics.raw-protein-table.v2` (1 credit). Upstream MassIVE `MSV000084264` (`PXD015258`, SPS-MS3) and `MSV000084266` (`PXD015261`, MS2-only, `CC0 1.0`) document the wider experiment; the teaching binary was the sole analyzed input.

## Offline Verification Commands (Zero Credentials)

```sh
python -B verify_companion.py
python -B design.py
```

When `local/input.pd.rda` is fetched on demand (`python -B pilot.py --fetch`), run `python -B verify_companion.py` and `python -B irs_baseline_check.py --source local/input.pd.rda --compare` to replay raw omissions, IRS algebraic cancellation (<1e-12), and raw star-graph parity (<1e-6) across all 11 real focal rows (9 unadjusted + 2 sample-loading P04406 rows).

## Public Workflow Docs, Product Boundaries & Agent Guardrails

1. **Explanatory CSVs vs. JSON Workflow Inputs:** Files in `results/` and `tables/` explain these examples and are **not** upload-ready JSON requests. Review https://lixiviant.ai/docs/modules/proteomics/plex-reference-audit/, https://lixiviant.ai/docs/modules/proteomics/plex-reference-design/, https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/, https://lixiviant.ai/docs/reference/, https://lixiviant.ai/docs/inputs/, https://lixiviant.ai/docs/quotes/, and https://lixiviant.ai/docs/mcp/ before preparing requests. Keep patient records, individual genetic data, and controlled-access files out of the service (https://lixiviant.ai/terms/).
2. **Critical Scientific Guardrails:**
   - Never claim a physical channel failed in `MSstatsTMT`, never infer p-values, confidence intervals, or lab failure rates from the 100 overlapping comparisons, and never claim native MSstatsTMT differential-abundance modeling was run.
   - Never describe P04406 as generally stable or as a biological increase; always note its unadjusted span (0.127 > 0.12) and that within-run channel-total equalization shifts k = 1 to [−0.035, +0.097].
   - Always keep the 1-spare menu separate from the 4-spare standard-only plan (6 units at 0.12), qualify every infeasibility with its eligible candidate family, name the 9 uncovered pairs on A–B-only plans, note that duplicate pool copies cannot catch common-cause error, and flag that ±0.03 conflicts with 23 of 50 unadjusted (24 of 50 sample-loading) gaps.
   - Never describe Layer 3 offline local checks as external API runs or charges, and stop at free quotes until the account holder approves spend (https://lixiviant.ai/pricing/, https://lixiviant.ai/billing-and-refunds/).

## References & Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/tmt-reference-channel-failure/
- **Lixiviant Workflow Documentation:**
  - `proteomics.plex-reference-audit.v1`: https://lixiviant.ai/docs/modules/proteomics/plex-reference-audit/
  - `proteomics.plex-reference-design.v1`: https://lixiviant.ai/docs/modules/proteomics/plex-reference-design/
  - `proteomics.raw-protein-table.v2`: https://lixiviant.ai/docs/modules/proteomics/raw-protein-table/
- **Platform Guides:** Endpoint reference (https://lixiviant.ai/docs/reference/), inputs (https://lixiviant.ai/docs/inputs/), quotes (https://lixiviant.ai/docs/quotes/), quickstart (https://lixiviant.ai/docs/quickstart/), MCP docs (https://lixiviant.ai/docs/mcp/), workflow catalog (https://lixiviant.ai/workflows), pricing (https://lixiviant.ai/pricing/), billing (https://lixiviant.ai/billing-and-refunds/), terms (https://lixiviant.ai/terms/)
- **Primary Source & Literature:** MSstatsTMT 2.22.0 (`data/input.pd.rda`, https://github.com/bioc/MSstatsTMT/blob/f19cc088e979b3b8d4b657de60778f9266055466/DESCRIPTION, Artistic-2.0 https://opensource.org/license/artistic-2-0); Huang et al. (2020) (https://doi.org/10.1074/mcp.RA120.002105, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/); Plubell et al. (2017) (https://doi.org/10.1074/mcp.M116.065524, CC BY 4.0); MassIVE `MSV000084264` / `PXD015258` (https://doi.org/10.25345/C5C08Z, CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/, provenance only); MassIVE `MSV000084266` / `PXD015261` (https://doi.org/10.25345/C53M2D, CC0 1.0, provenance only)
