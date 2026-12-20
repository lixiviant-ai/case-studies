# Agent Guidance: Auditing Circular ecDNA vs. Chromosomal HSR Amplicon Ties

This companion documents and verifies why sequence-based amplicon classifiers (`AmpliconArchitect`, `CoRAL`, `AmpliconClassifier` v2.0.1) label metaphase-FISH chromosomal homogeneously staining regions (HSRs) as circular `ecDNA` across all 103 unique classified GRCh38 amplicon graphs (107 features across 26 project-sample records / 24 distinct cell lines) in `AmpliconRepository.org` (`CC BY 4.0`). Autonomous bioinformatics agents should follow these rules whenever evaluating high-copy oncogene amplicons or recommending follow-up assays.

## Practical Rules for Agents Interpreting ecDNA Calls

1. **Never treat a sequence-based `ecDNA` label as cytogenetic separation from a chromosomal HSR.**
   Across all 22 cyclic `ecDNA` calls in the GRCh38 corpus (including metaphase-FISH HSR lines `COLO320HSR` AA 185×, `GBM39HSR` CoRAL 131×, and `PC3HSR_mono` CoRAL 125×), a detached circular molecule (Topology A) and a zero-circle chromosomal tandem HSR (Topology B) match every segment copy number, breakpoint junction, and subwalk up to 100 kb (`0/22` resolved). Even where `AmpliconClassifier` v2.0.1 improves the point call (reclassifying CoRAL ONT `COLO320HSR_amplicon4` as `FAN`), the underlying 3.55 Mb breakpoint cycle (1.37 Mb anchor) remains topologically tied through 100 kb reads.
2. **Check both physical span barriers (`L_anchor` and `L_monomer`) before ordering long-read re-sequencing.**
   Long reads resolve circularity only when read length clears the locus span barrier. Across all 22 cyclic `ecDNA` calls, mapped-host anchors span 132.3 kb to 1.32 Mb (median 569.2 kb) and full ectopic monomers span 132.3 kb to 7.32 Mb (median 1.26 Mb), so 20 kb HiFi, 50 kb ONT, and 100 kb UL-ONT clear `0/22` ties. Conversely, on compact monomers such as `HCC827_amplicon2` (6,505 bp) and `HCC827_amplicon3` (6,143 bp) (2 of 34 cyclic GRCh38 graphs), 20 kb HiFi clears the barrier and beats metaphase FISH on cost.
3. **Never lump all zero-explicit-cycle graphs together.**
   Inspect untruncated open paths in `*_cycles.txt` before declaring an amplicon strictly acyclic. Across the 69 zero-explicit-cycle GRCh38 graphs, 51 are strictly acyclic (0 closed cycles, 0 repeated segments; circularity excluded cleanly), 11 are foldback-only linear paths, and 7 contain embedded same-orientation loops inside open paths—including `PC3HSR_mono_amplicon7`, which `AmpliconClassifier` labels `ecDNA` (16×) despite zero closed cycles while `Path 1` carries a 68,205 bp self-loop (`3- -> 2- -> 15- -> 14- -> 13- -> 12- -> 3-`).
4. **Account for ectopic host-junction caveats and route unresolvable sequencing menus upfront.**
   Read-span barriers assume no read bridges an ectopic chromosomal host junction (`AmpliconArchitect` `source` edges connect to endogenous chromosomes, not ectopic integrations). When no read clears `L_anchor` or `L_monomer` and no ectopic host junction is observed, sequencing-only menus hit an unbreakable 50.0% minimax error floor at any replicate budget; route viable dividing cells to metaphase DNA FISH and frozen biopsies/PDX to CRISPR-CATCH PFGE.

## Local Verification & Public Lixiviant Workflows

- **Zero-dependency local check:** Run `python3 verify_ecdna_hsr_tie.py` (`<2s`, Python 3 standard library only) to verify all 24 frozen input SHA-256 hashes, 4 dominant showcase ties, 2 positive controls (`HCC827_amplicon2` and `GBM39` `hg19` Cycle 1), 2 strictly acyclic controls, and `PC3HSR_mono_amplicon7`'s 68,205 bp embedded loop.
- **Public Lixiviant Variant workflows (deterministic upfront quote, billed only for completed verified runs):**
  - `variant.analyze_tumor_cna` — Natively ingest `AmpliconArchitect`/`CoRAL` `*_graph.txt` and `*_cycles.txt` (with optional orthogonal evidence: single-cell CN dispersion, Circle-seq enrichment, or ectopic host junctions) to distinguish excluded acyclic loci, forced circular loci, and unresolved ecDNA/HSR ties (`https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/`).
  - `variant.design_distinguishing_assay` — Select the minimum-cost separating follow-up assay (deterministically or under noisy finite-channel worst-case risk budgets) from a sample's available lab menu (`https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/`).

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `AmpliconClassifier` v2.0.1 (`https://github.com/AmpliconSuite/AmpliconClassifier`), `AmpliconArchitect` v1.6.r2 / archive 1.3.r5 & 1.3.r2 (`https://github.com/AmpliconSuite/AmpliconArchitect`), `AmpliconSuite-pipeline` v1.6.2 (`https://github.com/AmpliconSuite/AmpliconSuite-pipeline`), `CoRAL` v3.1.1 / archive 2.2.0 (`https://github.com/AmpliconSuite/CoRAL`), `Decoil` 2.0.2 (`https://pypi.org/project/decoil/`), `CReSIL` v1.2.0 (`https://github.com/visanuwan/cresil`)
- **Primary Dataset & License:** Turner et al. (*Nature*, 2017, `PRJNA338012`, DOI `https://doi.org/10.1038/nature21356`), Wu et al. (*Nature*, 2019, `PRJNA506071`, DOI `https://doi.org/10.1038/s41586-019-1763-5`), Zhu et al. (*Genome Research*, 2024, `PRJNA1110283`, DOI `https://doi.org/10.1101/gr.279131.124`), Luebeck et al. (*Nature Methods*, 2026, `AmpliconRepository.org` `6af24d06ae2ff813c362ae2c`, `6af2505dcc6137830562b20e`, `6af25db03dbb2718e0630ffa`, DOI `https://doi.org/10.1038/s41592-026-03264-x`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
