# Bulk Tumor VAF + Copy Number: Subclone Phylogeny & Purity Ambiguity

Companion code, sanitized summary tables, and standalone verification script for the Lixiviant analysis:  
**[Same Bulk VAFs and Copy Numbers, Opposite Tumor Phylogenies and Purity Trajectories](https://lixiviant.ai/analyses/bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity/)**

## Key Finding

Standard bulk tumor deconvolution and phylogeny pipelines (`PyClone-VI`, `Pairtree`, `CONIPHER`, `Orchard`, `PhyClone`) output a single clustering, clone tree, or purity estimate under their default assumptions. Auditing two public, independently ground-truthed cancer cohorts shows why those pipelines often disagree on the exact same sequencing data:

- **Multi-region high-grade serous ovarian cancer (HGSOC `p2`, `p3`, `p9`; 13 biopsies, 9,956 SNVs; Zenodo 15065504, CC BY 4.0):** Even at ultra-deep targeted coverage (1,500× to 90,000×), `CONIPHER`, `Pairtree`, `Orchard`, and `PhyClone` disagree on 14 of 24 ground-truth clone pairs (58.3%). Auditing an idealized mixing profile matched strictly inside the 95% binomial confidence intervals of `p2`'s observed loci (*FLG* `(3,1)`, *ESRRG* `(3,1)`, *GLIS3* `(3,2)/(3,3)`) with `variant.analyze_tumor_cna` finds 47 compatible compositions from total CN + VAF, narrowing to 16 with allele-specific BAF and 10 even with haplotype-A phasing—leaving shared-trunk linear (*FLG* → *ESRRG* → *GLIS3*, *ESRRG* share 90.9% at right ovary Site 1) and shared-trunk branching (*FLG* → {*ESRRG*, *GLIS3*}, *ESRRG* share 45.5%) tied across all 27 bulk channels.
- **Longitudinal pediatric B-ALL (14 patients, 2–5 clinical draws; `morrislab/orchard`, MIT):** Nine of 14 longitudinal patients (64.3%) harbor exact linear-versus-branching ties across their clinical draws (including 38.7% of true branching sibling pairs confirmed by withheld PDX xenografts).
- **Longitudinal purity-direction flip on `SJBALL022611` (`D` → `R1` → `R2`):** Without allele-specific BAF, heterozygous `CN=(1,1)` versus copy-neutral LOH `CN=(2,0)` at trunk `cl1` admits 194 compatible diploid profiles—including shared-trunk histories spanning a 46% purity drop (`96% → 52%`, rebounding to `59%`) and a 48% purity surge (`48% → 71%`, dipping to `67.5%`). Adding allele-specific BAF `(1,1)` locks in all three purities (`96% → 97% → 97%`) and collapses 194 → 2 shared-trunk histories, yet still leaves linear (`cl1 → cl5 → cl6`, PDX truth) and parallel branching (`cl1 → {cl5, cl6}`) completely tied.
- **What resolves each tie:** Allele-specific BAF / haplotype-phased copy number settles copy-neutral LOH purity ambiguity (`194 → 2` on `SJBALL022611`), whereas targeted single-cell DNA co-occurrence is needed to break the remaining linear-versus-branching tie in both cohorts—confirmed by `variant.design_distinguishing_assay`.

## 10-Second Offline Verification (No External Dependencies)

Run the standalone pure-Python verifier to confirm directly through the textbook bulk mixing equations that all three shared-trunk opposing pairs reproduce identical bulk mean copy numbers, BAFs, and VAFs (`Max |Delta| = 0.000000` across 72 total channels):

```bash
python3 verify_bulk_vaf_alias.py
```

## Full Baseline Reproduction

Third-party patient tables are not stored in this repository. Fetch them directly from Zenodo (`15065504`) and GitHub (`morrislab/orchard`) with SHA-256 verification, then run the baseline comparison script:

```bash
bash fetch_public_data.sh ./raw_public_data
python3 run_baseline.py --data-dir ./raw_public_data/extracted
```

## Directory Contents

- `verify_bulk_vaf_alias.py` — Pure Python 3 standard-library check of all three shared-trunk opposing scenario pairs (72 bulk channels).
- `fetch_public_data.sh` — Downloads and SHA-256-verifies upstream HGSOC (`CC BY 4.0`) and B-ALL (`MIT`) archives.
- `run_baseline.py` — Reproduces the HGSOC 4-tool concordance table, 14-patient B-ALL longitudinal tie census, and `PyClone-VI` clustering runs.
- `summary_tables/` — Sanitized CSV summaries (`hgsoc_tool_concordance.csv`, `pyclone_vi_summary.csv`, `ball_longitudinal_ties.csv`, `lixiviant_audit_summary.csv`, `alias_scenarios.csv`).
- `figures/bulk_vaf_cna_audit.png` — Main comparison figure.
- `DATA_PROVENANCE.md` — Verified dataset licenses, DOIs, checksums, and citations.
- `AGENTS.md` — Short reference guide for automated bioinformatics agents.

## Workflow Links

- [variant.analyze_tumor_cna](https://lixiviant.ai/docs/modules/variant/)
- [variant.design_distinguishing_assay](https://lixiviant.ai/docs/modules/variant/)
- [phylo.cna.raw](https://lixiviant.ai/docs/modules/phylogenetics/)
