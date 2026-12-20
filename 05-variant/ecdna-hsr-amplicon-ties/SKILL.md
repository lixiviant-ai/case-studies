---
name: ecdna-hsr-amplicon-tie-audit
description: Audit AmpliconArchitect and CoRAL focal amplicon graphs for circular ecDNA vs. chromosomal tandem HSR topological ties, compute mapped-anchor and ectopic-monomer span barriers, separate strictly acyclic loci from foldback and open-path embedded loops, and select minimum-cost deterministic or noisy reflex assays.
---

# Circular ecDNA vs. Chromosomal HSR Amplicon Audit Checklist

Use this skill whenever an `AmpliconArchitect`, `CoRAL`, `AmpliconClassifier`, `Decoil`, or `CReSIL` pipeline calls a high-copy tumor focal amplification `ecDNA` and a downstream research or clinical decision depends on distinguishing autonomous circular ecDNA from an integrated chromosomal HSR.

## Step-by-Step Procedure

1. **Record upstream tooling versions and full untruncated graph inputs:**
   Keep the unmodified `*_graph.txt` and `*_cycles.txt` files together with exact tool versions (`AmpliconArchitect`, `CoRAL`, `AmpliconClassifier`). Note whether `AmpliconClassifier` v2.0.1 reclassified a locus (for example, CoRAL `COLO320HSR_amplicon4` as `FAN`) while retaining closed cycles in the graph.
2. **Audit native graph topology and span identifiability (`variant.analyze_tumor_cna`):**
   Upload `*_graph.txt`, `*_cycles.txt`, and your selector JSON to `variant.analyze_tumor_cna` (`https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/`). Separate amplicons into four operational buckets before ordering wet-lab work:
   - **Strictly acyclic (circularity excluded):** 0 explicit closed cycles and 0 repeated segments across full untruncated paths (51/103 GRCh38 graphs; no follow-up needed).
   - **Foldback-only linear or open-path embedded loops:** 0 explicit closed cycles, kept distinct from strictly acyclic controls (`11` foldback linear + `7` open-path embedded loops such as `PC3HSR_mono_amplicon7`'s 68,205 bp `3- -> ... -> 3-` loop in `Path 1`).
   - **Span-resolved cyclic loci:** Read span exceeds the shared mapped chromosomal anchor `L_anchor` or full ectopic monomer `L_monomer` (e.g., `HCC827_amplicon2` at 6,505 bp and `HCC827_amplicon3` at 6,143 bp resolve cleanly at 20 kb HiFi).
   - **Unresolved ecDNA/HSR ties:** Detached circular ecDNA (Topology A) and zero-circle chromosomal tandem HSR (Topology B) yield identical copy numbers, junctions, and subwalks through the available read length (22/22 cyclic `ecDNA` calls at <=100 kb; `L_anchor` 132.3 kb–1.32 Mb, `L_monomer` 132.3 kb–7.32 Mb).
3. **Integrate orthogonal evidence when available (`variant.analyze_tumor_cna`):**
   If confirmed ectopic host-flanking reads, single-cell copy-number dispersion, or Circle-seq enrichment exist, pass them via optional `orthogonal_evidence` in `variant.analyze_tumor_cna` (`https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/`). Remember that `AmpliconArchitect` `source` edges connect to endogenous native chromosomes rather than ectopic integration sites.
4. **Select the minimum-cost separating reflex assay (`variant.design_distinguishing_assay`):**
   Pass the tied topology pair plus the lab's actual sample-compatible assay menu (with caller-supplied cost weights and optional per-run channel accuracies) to `variant.design_distinguishing_assay` (`https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/`):
   - Compact monomers (`<20 kb`, e.g. `HCC827_amplicon2` 6.5 kb): selects 20 kb HiFi over FISH.
   - Viable dividing cells with tied megabase cycles: skips zero-information sequencing and selects metaphase DNA FISH (or 3× FISH under illustrative 95% channels for <=1% worst-case error, 0.725%).
   - Frozen biopsies or PDX lacking metaphase spreads: selects CRISPR-CATCH PFGE (or 3× PFGE under 95% channels, 0.725% error).
   - Sequencing-only menus when barriers exceed read length: flags the menu as unresolvable upfront (50.0% minimax error floor at any replicate budget).
5. **Verify controls:**
   Run `python3 verify_ecdna_hsr_tie.py` inside `05-variant/ecdna-hsr-amplicon-ties` (`<2s`, Python 3 standard library only) to confirm all 24 frozen input SHA-256 digests, all 4 showcase ties, both positive controls (`HCC827_amplicon2` and `GBM39` `hg19` Cycle 1), both strictly acyclic negative controls, and `PC3HSR_mono_amplicon7`'s embedded open-path loop.

## References & Live Backlinks
- **Canonical Analysis:** https://lixiviant.ai/analyses/ecdna-hsr-amplicon-ties/
- **Lixiviant Workflows:**
  - `variant.analyze_tumor_cna`: https://lixiviant.ai/docs/modules/variant/analyze-tumor-cna/
  - `variant.design_distinguishing_assay`: https://lixiviant.ai/docs/modules/variant/design-distinguishing-assay/
- **Upstream Baseline Tools:** `AmpliconClassifier` v2.0.1 (`https://github.com/AmpliconSuite/AmpliconClassifier`), `AmpliconArchitect` v1.6.r2 / archive 1.3.r5 & 1.3.r2 (`https://github.com/AmpliconSuite/AmpliconArchitect`), `AmpliconSuite-pipeline` v1.6.2 (`https://github.com/AmpliconSuite/AmpliconSuite-pipeline`), `CoRAL` v3.1.1 / archive 2.2.0 (`https://github.com/AmpliconSuite/CoRAL`), `Decoil` 2.0.2 (`https://pypi.org/project/decoil/`), `CReSIL` v1.2.0 (`https://github.com/visanuwan/cresil`)
- **Primary Dataset & License:** Turner et al. (*Nature*, 2017, `PRJNA338012`, DOI `https://doi.org/10.1038/nature21356`), Wu et al. (*Nature*, 2019, `PRJNA506071`, DOI `https://doi.org/10.1038/s41586-019-1763-5`), Zhu et al. (*Genome Research*, 2024, `PRJNA1110283`, DOI `https://doi.org/10.1101/gr.279131.124`), Luebeck et al. (*Nature Methods*, 2026, `AmpliconRepository.org` `6af24d06ae2ff813c362ae2c`, `6af2505dcc6137830562b20e`, `6af25db03dbb2718e0630ffa`, DOI `https://doi.org/10.1038/s41592-026-03264-x`, CC BY 4.0 `https://creativecommons.org/licenses/by/4.0/`)
