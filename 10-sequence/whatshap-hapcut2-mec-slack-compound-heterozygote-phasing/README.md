# Single-Read Phasing Cuts Hidden Behind Connected PS Blocks and PQ = 100

This companion repository packages the reproducibility data, focal-locus matrices, figure scripts, and standalone verifier for Lixiviant's phasing audit of connected `PS` blocks across 101 PS-bridged clinical genes from a 104-gene multi-het panel (14,374 coding and canonical-splice pair-arm rows) in NIST GIAB `HG002` (`GRCh38`, CC0). Baselines test [`WhatsHap 2.8`](https://pypi.org/project/whatshap/2.8/), [`HapCUT2 v1.3.4`](https://github.com/vibansal/HapCUT2/releases/tag/v1.3.4), and [`LongPhase v2.1.2`](https://github.com/twolinin/longphase/releases/tag/v2.1.2) alongside live Lixiviant workflows [`sequence.phase-haplotypes.v1`](https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/) and [`sequence.design-phasing-panel.v1`](https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/).

Whereas an earlier [`HG002` callset-equivalence and phasing study](https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/) examined VCF representation discordance and unbridged 0-read gaps, this repository audits loci where current read-backed phasers actively emit phased `0|1` or `1|0` genotypes inside one `PS` block.

![Two-panel dark-plate comparison of read-backed phasing fragility across 101 PS-bridged clinical genes (14,374 coding and canonical-splice pairs) in NIST GIAB HG002 at Illumina 29.39x and PacBio HiFi 9.44x against T2T-Q100 v5.0q. Panel A plots exact MEC read flip margins for six single-read clinical cuts against two locked positive controls: FLG (90 pairs across a 15x6 Q26 cut), KCNH2 (591 bp, Q34), and KNG1 (2.8 kb, Q40) sit at 1 read despite HapCUT2 PQ 100 (plus 1 NACA pair, totaling 93 of 199 fragile unit pairs), NACA sits at 1 read across all 4 of 4 audited non-MUC1 WhatsHap switch errors, CYP2D6 splice (Q24) and TUBGCP6 HiFi (24.4 kb, Q29) sit at 1 read, whereas positive controls NAT2 (Illumina) and GAA (HiFi 9.44x and 13.90x) lock at 5 and 10 reads. Panel B separates Illumina 3-stratum switch-error rates (0 to 15% scale) from HiFi 9.44x true-Phred rates (0 to 100% scale) for fragile calls versus locked calls: outside MUC1, WhatsHap catches 4 of 176 (2.27%, all NACA) versus 0 of 281 locked while HapCUT2 shows 0 of 137 versus 0 of 520; on T2T-CMRG consensus and all 104 genes, MUC1 drives Illumina HapCUT2 ratios (8.54% vs 1.50% unit; 11.11% vs 2.87% Phred); on HiFi 9.44x, 15 of 19 (78.95%, all from 1 DSPP indel at PQ 24) fragile calls err versus 32 of 927 (3.45%) locked.](figures/mec-slack-compound-het-hero.png)

## Quickstart: Verify Every Number Locally (< 3 Seconds)

No Lixiviant account, external Python packages, or BAM downloads are needed to verify every cohort summary, focal-locus flip margin, near-optimal spectrum, Marmur-Doty primer Tm calculation, and file digest:

```bash
python3 -B verify_mec_slack.py
```

The standalone verifier uses only the Python 3 standard library and checks four independent layers directly from `data/`:

1. **Exact primal and dual MEC/WMEC phasing** from `data/hero_locus_fragments.tsv`: recomputes `NACA` (4 sites, 8 fragments, cost 1, spectrum [1, 2, 1, 0, 1]), `KCNH2` (6 sites, 29 fragments, margin 1 read / 34 Phred), `CYP2D6` (4 sites, 14 fragments, margin 1 read / 24 Phred), and `TUBGCP6` at 9.44× HiFi (24 sites, 12 reads via exact 2,048-partition dual read phasing, margin 1 read / 29 Phred). It also confirms positive control `NAT2` (5 reads / 172 Phred) and zero false locked calls on negative controls.
2. **GRCh38 20-bp flank thermodynamics** across all 9 panel designs in `data/panel_design_summary.csv`: checks `KCNH2` (632 bp, 4 relative cost units), `CYP2D6` (892 bp routing around an 85.0% GC flank at 4 relative cost units), `NACA` (1,159 bp, 6 relative cost units), and 3/3 unresolvable fragmented 300-bp FFPE regimes.
3. **Full three-stratum cohort reconciliation** across all 14,374 PS-connected pair-arm rows in `data/pair_level_audit.csv` against `data/sanitized_summary.csv`: verifies exact truth concordance (2,847/2,847 non-`MUC1` PS-connected pairs, 3,148/3,198 overall with 50 `MUC1` VNTR disagreements), non-`MUC1` vs. `MUC1` ratios, and `scope_refused` counts (components exceeding declared exact component limits). It also reconciles the 4 Illumina PQ = 100 single-read cuts (`FLG` 90 pairs + `KCNH2` + `KNG1` + `NACA`), the 9.44× HiFi `DSPP` indel switch-error cluster (15/19 vs. 32/927, exact 22.87×), and `WhatsHap` 15 vs. 20 downsampling flips in `DSPP` (16 fixed, 1 broken).
4. **Citation registry and SHA-256 manifest coverage** across `data/citations_verified.json` (16/16 verified DOIs) and `sha256_manifest.json`.

![Three-panel dark-plate locus audit in NIST GIAB HG002 showing read-level single-molecule bridges and targeted confirmation panel costs. Panel A displays all 8 Illumina 29.39x fragments spanning 4 coding sites in NACA (chr12:56,717,735 to 56,718,853; 1,118 bp; two 69-bp indels and two SNVs): four concordant reads (f4 to f7) lock the interior indel-SNV pair at a 4-read margin, whereas a 2-to-1 split on site 0 (f1 and f2 against f3) and a single bridging read to site 3 (f8) leave 5 of 6 pairs at flip margin 1 (minimum MEC cost 1, spectrum 1, 2, 1, 0, 1), flagging all 4 of 4 WhatsHap 2.8 switch errors against T2T-Q100 and CMRG truth. Panel B shows all 29 Illumina fragments across 6 SNVs in KCNH2 (chr7:150,950,481 to 150,951,898), where 24 left-block reads and 4 right-block reads connect across the 591 bp coding gap solely through fragment f6 (Q34 and Q41; flip margin 1 read and 34 Phred) even though HapCUT2 stamps all 6 sites with PQ 100. Panel C compares sequence.design-phasing-panel.v1 amplicon relative costs on standard HMW DNA for KCNH2 (632 bp, cost 4), CYP2D6 (892 bp, cost 4 after excluding 7 of 11 candidates around an 85.0% GC flank), and NACA (1,159 bp, cost 6) against a cost-25 targeted long-read panel, while marking fragmented 300-bp FFPE and strict primer Tm regimes as unresolvable across all 3 loci.](figures/mec-slack-compound-het-reads.png)

## Headline Results Across Three Truth Strata

Fragile covers margin 1 read (unit MEC) or 1 to 30 Phred (true BAM Phred WMEC), excluding margin 0 exact ties; locked requires margin above 2 reads or above 60 Phred.

| Arm and matrix mode | Audited / total PS (`scope_refused`) | Fragile (T2T-scored: all 104 / `T2T == CMRG` / non-`MUC1`) | Locked (T2T-scored: all 104 / `T2T == CMRG` / non-`MUC1`) | Cluster provenance & PQ = 100 |
| :--- | :--- | :--- | :--- | :--- |
| Illumina 29.39× `WhatsHap` unit | 682 / 3,452 (6 genes refused) | 18/203 (8.87%; 261 audited) / 9/185 / **4/176 (2.27%)** | 8/296 (2.70%) / 8/296 / **0/281 (0.00%)** | Catches 4/4 non-`MUC1` errors (all in `NACA`) |
| Illumina 29.39× `HapCUT2` unit | 840 / 2,830 (5 genes refused) | 14/164 (8.54%; 199 audited) / 5/146 / **0/137 (0.00%)** | 8/535 (1.50%) / 8/535 / **0/520 (0.00%)** | 30/30 audited errors in `MUC1`; 93/199 (46.7%) PQ = 100 across 4 cuts (`FLG` 90 + `KCNH2` + `KNG1` + `NACA`) |
| Illumina 29.39× `HapCUT2` true-Phred | 840 / 2,830 (5 genes refused) | 14/126 (11.11%; 165 audited) / 5/108 / **0/99 (0.00%)** | 16/557 (2.87%) / 16/557 / **0/529 (0.00%)** | 90/165 (54.5%) PQ = 100 (all 90 from 1 `FLG` Q26 cut) |
| HiFi 9.44× `HapCUT2` true-Phred | 984 / 4,724 (33 genes refused) | 15/19 (78.95%; 49 audited) / 15/19 / **15/19 (78.95%)** | 32/927 (3.45%) / 32/927 / **32/927 (3.45%)** | 22.87× across all strata; all 15 from 1 `DSPP` indel (PQ = 24); `LongPhase` 0/3,786 non-`MUC1` |

## Repository Layout

- `verify_mec_slack.py`: Zero-dependency Python 3 verifier recomputing all 4 verification layers in under 3 seconds.
- `run_baseline_phasing.sh`: Reproducible `samtools 1.21`, `WhatsHap 2.8`, `HapCUT2 v1.3.4`, and `LongPhase v2.1.2` commands using HTTP range slices against public NIST GIAB `HG002` BAMs.
- `run_lixiviant_audit.py`: Builds documented public JSON payloads for `sequence.phase-haplotypes.v1` directly from `data/hero_locus_fragments.tsv`.
- `data/`: Sanitized cohort audit tables (`pair_level_audit.csv`, `sanitized_summary.csv`), frozen focal-locus read matrices (`hero_locus_fragments.tsv`), control/spectrum records (`controls_and_spectrum.csv`), targeted panel summaries (`panel_design_summary.csv`), tool versions (`upstream_versions.json`), and verified DOIs (`citations_verified.json`).
- `figures/`: Self-contained dark-plate figure renderer (`render_figures.py`), `lixfig.py`, PNG/SVG exports, JSON manifests, and panel mapping (`figures/README.md`).
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`: Agent operational instructions, reusable audit procedure, and complete data/license provenance.

## Prepare a Lixiviant Request Payload

```bash
python3 -B run_lixiviant_audit.py --locus KCNH2_illumina30x_pq100_cut --mode unit --slack 1 --out kcnh2_request.json
python3 -B run_lixiviant_audit.py --locus NACA_illumina30x_switch_error --mode unit --slack 1 --dry-run
```

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/whatshap-hapcut2-mec-slack-compound-heterozygote-phasing/
- **Lixiviant Workflows:**
  - `sequence.phase-haplotypes.v1`: https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - `sequence.design-phasing-panel.v1`: https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/
- **Related Analysis & Platform:**
  - Callset equivalence & unbridged phasing gaps (`HG002`): https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/
  - Workflow catalog: https://lixiviant.ai/workflows
  - MCP server: https://lixiviant.ai/mcp
  - Companion repository: https://github.com/lixiviant-ai/case-studies/tree/main/10-sequence/whatshap-hapcut2-mec-slack-compound-heterozygote-phasing
- **Upstream Baseline Tools:** `WhatsHap` 2.8 (https://pypi.org/project/whatshap/2.8/, MIT), `HapCUT2` v1.3.4 (https://github.com/vibansal/HapCUT2/releases/tag/v1.3.4, BSD-2-Clause), `LongPhase` v2.1.2 (https://github.com/twolinin/longphase/releases/tag/v2.1.2, GPL-3.0), `SAMtools / BCFtools` 1.21 (https://github.com/samtools/samtools, MIT)
- **Primary Dataset & License:** NIST GIAB `HG002` `GRCh38` (`NISTv4.2.1` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/, `CMRG v1.00` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/, DOI https://doi.org/10.18434/mds2-2475, `T2T-HG002-Q100 v5.0q` https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz, CC0 1.0 https://creativecommons.org/publicdomain/zero/1.0/)
