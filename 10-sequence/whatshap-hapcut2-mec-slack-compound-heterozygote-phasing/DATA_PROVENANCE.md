# Data Provenance & Licensing

Every table, fragment matrix, and figure in this companion repository derives exclusively from open-access, consented public NIST Genome in a Bottle (GIAB) `HG002` (NA24385) benchmarks on `GRCh38` (CC0 / Public Domain). Zero raw BAMs, raw VCFs, private credentials, or internal engine logs are redistributed here.

## Primary Public Datasets

| Resource | Version / Checksum | Upstream URL & DOI | License |
| :--- | :--- | :--- | :--- |
| NIST GIAB `HG002` Small Variants | `NISTv4.2.1` (`GRCh38`) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/ (DOI https://doi.org/10.1016/j.xgen.2022.100128) | CC0 1.0 (https://creativecommons.org/publicdomain/zero/1.0/) |
| NIST GIAB Challenging Medically Relevant Genes | `CMRG v1.00` (`GRCh38`, 273 genes) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/ (DOI https://doi.org/10.18434/mds2-2475) | CC0 1.0 |
| T2T-HG002-Q100 Diploid Assembly Truth | `v5.0q` (`DeFrABB`, MD5 `c71acc71069bf7cd7f51eb8fb0c1a1ab`) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz (DOI https://doi.org/10.1101/2025.09.21.677443) | CC0 1.0 |
| GIAB `HG002` Illumina 60× PCR-Free BAM | Sliced `-s 42.5` (29.39× BED mean, 574,674 reads) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam | CC0 1.0 |
| GIAB `HG002` PacBio HiFi Revio 48× BAM | MD5 `72721742ea4a90a8301e1086496d82c1`; sliced `-s 42.2083` (9.44×) & `-s 42.3125` (13.90×) | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam | CC0 1.0 |
| `ACMG SF v3.2` Gene Panel | 81 genes (Miller et al. 2023, Table 1) | https://doi.org/10.1016/j.gim.2023.100866 | Published policy table |
| `CPIC` Level A Pharmacogenes | 21 genes (`CPIC` REST API) | https://api.cpicpgx.org/v1/pair?cpiclevel=eq.A (DOI https://doi.org/10.1038/clpt.2010.279) | CC0 1.0 |

## Upstream Baseline Software & Versions

Exact tested releases and flags are frozen in `data/upstream_versions.json`:

- **`WhatsHap` 2.8** (MIT, https://pypi.org/project/whatshap/2.8/, https://github.com/whatshap/whatshap): default `--internal-downsampling 15` vs. sensitivity `--internal-downsampling 20` (hard maximum 23). Emits no `FORMAT/PQ` tag.
- **`HapCUT2` v1.3.4** (BSD-2-Clause, https://github.com/vibansal/HapCUT2/releases/tag/v1.3.4): `extractHAIRS --indels 1 --mmq 20 --mbq 13` (with `--pacbio 1` on HiFi) followed by `HAPCUT2 --outvcf 1`. Writes column 11 (`mismatch_quality`) into VCF `FORMAT/PQ` while leaving column 10 (`switch_quality`) blank (`.`) on all 5,069 Illumina lines.
- **`LongPhase` v2.1.2** (GPL-3.0, https://github.com/twolinin/longphase/releases/tag/v2.1.2): HiFi arms only, default `--pb --indels -t 4` (`-q 1`) vs. parity `-q 20`. Emits no `FORMAT/PQ` tag; 0/3,786 (9.44×) and 0/4,136 (13.90×) non-`MUC1` switch errors.
- **`SAMtools` & `BCFtools` 1.21** (MIT, https://github.com/samtools/samtools): deterministic BAM slicing (`samtools view -M -L`) and truth VCF extraction (`bcftools view -R`).

## Cohort Construction & Integrity Digests

- Taking the union of `ACMG SF v3.2` (81 genes), `CPIC` Level A (21 genes), and `CMRG v1.00` (273 genes) and then filtering `HG002` `NISTv4.2.1` + `CMRG v1.00` to union genes carrying at least two coding or canonical-splice heterozygotes (`0/1 GT`) produced the 104-gene multi-het panel (2.87 Mb) with 5,760 strictly unphased `0/1 GT` heterozygotes (4,801 SNVs and 959 indels). Across all arms, 101 of 104 genes formed PS-bridged coding or canonical-splice pairs (`RYR2`, `TTN`, and `ZAN` had no PS-bridged coding or canonical-splice pairs), giving 14,374 rows in `data/pair_level_audit.csv`.
- Truth concordance between `T2T-HG002-Q100 v5.0q` and `CMRG v1.00` is 2,847/2,847 (100.0%) across non-`MUC1` PS-connected pairs (2,848/2,848 total non-`MUC1`), and 3,148/3,198 PS-connected overall (3,149/3,199 total) with 50 `MUC1` VNTR disagreements.
- Every file in this companion folder is checksummed in `sha256_manifest.json` and audited by `python3 -B verify_mec_slack.py`. Sixteen literature DOIs in `data/citations_verified.json` were verified via Crossref and DataCite registries.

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
