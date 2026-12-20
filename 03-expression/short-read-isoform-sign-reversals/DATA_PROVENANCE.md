# Data Provenance & Verification Record

## Primary Benchmark Dataset
- **Study:** LRGASP Human Differentiation Benchmark (`H1-hESC` vs. `H1-DE` definitive endoderm, biological triplicates `n = 3` vs. `n = 3` split from identical RNA aliquots).
- **Citation:** Pardo-Palacios, F. J. et al. *Systematic assessment of long-read RNA-seq methods for transcript identification and quantification.* *Nature Methods* 21, 1349–1363 (2024). https://doi.org/10.1038/s41592-024-02298-3
- **Reuse License:** [ENCODE External Data Use Policy](https://www.encodeproject.org/about/data-use-policy/) (open, unrestricted commercial and academic reuse with citation). Non-commercial datasets (specifically `SG-NEx`, `CC BY-NC 4.0`) and controlled-access clinical datasets were explicitly excluded.

## Locked Reference Annotation (Shared Across Short-Read & Long-Read Pipelines)
- **Source:** `https://cgl.gi.ucsc.edu/data/LRGASP/data/references/` (GENCODE v38 + SIRVs; Frankish et al., *Nucleic Acids Research* 2021, https://doi.org/10.1093/nar/gkaa1087)
- `lrgasp_gencode_v38_sirvs.gtf.gz` — 50,164,004 bytes — SHA-256 `4902eb8a2e3322ab5afac68b148c236d99a7f510a448f51b02c0e35b2eafa1bf`
- `lrgasp_grch38_sirvs.fasta.gz` — 886,476,097 bytes — SHA-256 `e7826285c9d6a1ea0ddce5eb726657864e43b68933937112ec5ac1c43a392556`
- Reference transcripts extracted via `gffread 0.12.7` (237,188 transcripts; 236,522 unique sequences indexed by `Salmon 1.10.1` with a transcriptome-only `k = 31` index without genome decoys; 236,346 endogenous human transcripts).

## Evaluation Protocol & Scope Disclosure
- **Blind-first benchmark freeze (2026-12-04):** Illumina short-read quantification (`Salmon`), differential baselines (`DESeq2` with `txOut = TRUE`, `Swish` with 30 bootstraps and `nperms = 100`), and transcriptome-wide short-read identifiability classifications across 4,554 confident multi-isoform calls were completed on Illumina short reads alone (`2026-12-05T03:12:13Z`) before downloading and scoring the matched PacBio Sequel II alignments (`2026-12-05T03:12:52Z`) against the same GENCODE v38 catalog in strict reference-only mode (zero novel transcript discovery).
- **Live Wave 2 workflow verification (2026-12-20):** Raw 50 GiB ENCODE FASTQ archives and full per-sample Salmon directories were not retained on disk post-2026-12-04, so the 4,554-call cohort calibration and 217-call targeted-assay totals remain frozen 2026-12-04 outputs. Live [`expression.isoform`](https://lixiviant.ai/docs/modules/expression/isoform/) was verified directly on the frozen 20 × 16 `KAT7` locus (16/16 transcript parity, flagging `ENST00000424009.6` as sign-unresolved while confirming canonical `ENST00000259021.9` down and sibling `ENST00000675278.1` up) and on an equal-arm `KAT7` null control (0/16 confirmed directional, 0/16 high-risk).
- **PacBio `KAT7` splice-chain tolerance note:** `KAT7` `ENST00000424009.6` has 14 → 42 exact 0-bp 13-intron full-splice-match PacBio reads (14 → 43 under the ±3 bp splice-junction tolerance stored in `summary_isoform_audit.csv`; FSM log2FC = +0.88).

## Illumina Paired-End Short Reads (ENCODE HiSeq 2500 — Barbara Wold Lab)
- `H1-hESC`: [`ENCSR588EJX`](https://www.encodeproject.org/experiments/ENCSR588EJX/) | `H1-DE`: [`ENCSR266XAJ`](https://www.encodeproject.org/experiments/ENCSR266XAJ/)

| Sample | Mate | Accession | Bytes | MD5 | SHA-256 |
| :--- | :--- | :--- | ---: | :--- | :--- |
| `H1_hESC_rep1` | R1 | `ENCFF892WVN` | 4,251,673,712 | `054ddcb91183ac18fb2916d3da5ae059` | `0f3384a9f901f4bc8b559cbf0e84fd5fec769f33489792cdff9b757cebd8f8b6` |
| `H1_hESC_rep1` | R2 | `ENCFF481BLH` | 4,364,808,781 | `f8d662a730ae290bd8241951672e8312` | `0f3dc33d5091462a20c847eedd771d886316c05d581358bba99fe83f7c9eda5e` |
| `H1_hESC_rep2` | R1 | `ENCFF980IUG` | 4,011,356,030 | `464b822b9482398ea4c669c16b636e5c` | `13a816ae7679449cb04c1d143f96c2ccae22742c5b6ac9e28b02e68fa7172d75` |
| `H1_hESC_rep2` | R2 | `ENCFF545DTW` | 4,157,145,243 | `c053f6206212d39bd14d6a37ebe192ae` | `bbe0750fd7fdb5311f26da66c8febb911e19f98294a3b70bb7ad03227d124b19` |
| `H1_hESC_rep3` | R1 | `ENCFF092JRM` | 4,467,072,704 | `e2183aab0679a8636b17213a57a1cd11` | `35ca02e1a6ae5a2dbb1e938e7d99262eb2fe4df127b089808a427bdf9419e5e3` |
| `H1_hESC_rep3` | R2 | `ENCFF441VMT` | 4,598,323,406 | `83d3f5a349d0e5654b58e8db96e59da` | `be4265c11e8ebcc315afafc1864a0c288ad5ada3ce925c5e3468a8b2d8e97bdb` |
| `H1_DE_rep1` | R1 | `ENCFF783SRR` | 4,246,538,259 | `54e06f3b6207224c265b1aab8937b07d` | `a82563fa3fecf43cdd054b8fed31b2ab810fad5d222eaafd48f7cb051ba40108` |
| `H1_DE_rep1` | R2 | `ENCFF451LZF` | 4,422,559,274 | `9105e84076b374b9a81c4a9241be3f10` | `70ba7570c974d322a6d474ddb05464043c6e7c0d2264ad4bc828bf6f4ea0a41e` |
| `H1_DE_rep2` | R1 | `ENCFF498FDF` | 4,191,512,806 | `12d17c1b32c15cc1d34945ddc112be21` | `923c6d07a1bb408fd57fdad5dcdda2a41711aa338b17b83cc3bf57ec56cd88b7` |
| `H1_DE_rep2` | R2 | `ENCFF181VTP` | 4,318,935,438 | `fa22299e45f8e7f95ff3e19e4a33ef76` | `5a4c9d87cb01a235870a3c8060e0b30f500d7a4aa67f2dd0922a84a7989ea859` |
| `H1_DE_rep3` | R1 | `ENCFF962ARN` | 4,073,058,578 | `917b1d5bd525ad92f91ac759013a123a` | `ee4e16d3db5bd36a52da9091d64463fb7c5dd3b56fe5e8864183847be626a8ab` |
| `H1_DE_rep3` | R2 | `ENCFF767RMY` | 4,219,164,968 | `241580156f802dd294bb89bc05b74274` | `5ac5e7e6e065104df4a1180ab52755f3ece2357dfc7ce54802cbeea47746849a` |

## Matched PacBio Sequel II Full-Length Long Reads (ENCODE — Ali Mortazavi Lab)
- `H1-hESC`: [`ENCSR271KEJ`](https://www.encodeproject.org/experiments/ENCSR271KEJ/) | `H1-DE`: [`ENCSR127HKN`](https://www.encodeproject.org/experiments/ENCSR127HKN/)

### Official ENCODE GRCh38 Aligned BAMs (Quantified Strictly Reference-Only Against GENCODE v38)
| Sample | Accession | Assembly | Bytes | MD5 | SHA-256 |
| :--- | :--- | :--- | ---: | :--- | :--- |
| `H1_hESC_rep1` | `ENCFF213XDA` | `GRCh38` | 218,443,674 | `b6cfed914b16db47d8e493454cc1fca1` | `676536c0c8dadc0074620a6c396c4efb8a5d6aec266c4aefa11c9c5764eec029` |
| `H1_hESC_rep2` | `ENCFF281VKZ` | `GRCh38` | 70,990,358 | `793881c36cc3f73a7773b044f591a4c8` | `7cae9e6653b471c674a84d89d2e6dd41ccf01c7440d6e8f2880fab1bb0fcf1c1` |
| `H1_hESC_rep3` | `ENCFF250BDM` | `GRCh38` | 370,169,092 | `f191df4af689bc704bce46561ce6a262` | `ce9222fe46315d426597ecee51baa46bfe919fe7ba166133cb494afda772aa80` |
| `H1_DE_rep1` | `ENCFF362CPC` | `GRCh38` | 435,575,270 | `62502be9732f08cc28abd23f9d476598` | `76c6639a9bdd43cef8be3e1e92322eb1cdb7e2ef007b594b69c1028f8a72cc10` |
| `H1_DE_rep2` | `ENCFF168AZV` | `GRCh38` | 355,059,671 | `61c93aaa848a73f3bd4bec8df0ebe0df` | `a69468ed3eac011133dd8c4819dd8b67893c0918bf9c6f552179abad0bfe2b1c` |
| `H1_DE_rep3` | `ENCFF940WVU` | `GRCh38` | 450,607,355 | `154b74ba75d36c90bebbdb80bc3c30c2` | `f6d763852fa3be2bd5909b36db4d49d6fb638cfaa0f00d39d7e2fba57dfcc846` |

### Raw PacBio Sequel II FASTQs (Downloaded for Independent Hero-Gene Verification)
| Sample | Accession | Bytes | MD5 | SHA-256 |
| :--- | :--- | ---: | :--- | :--- |
| `H1_hESC_rep1` | `ENCFF853OFP` | 548,819,161 | `93a8fec52dcec8f16682c7379d9db64e` | `c0341b1775dae328e979db0e73b121e4baf2d80083a3985e73fce8e9bd410497` |
| `H1_hESC_rep2` | `ENCFF400BQQ` | 161,774,193 | `7447c004b4cab3d9ef1cdd76d796d4d3` | `8b843fc151050b9fdf5c4f08ec9b6c2f6fcffdc3dc305993d884c4925793224e` |
| `H1_hESC_rep3` | `ENCFF436GKZ` | 962,635,867 | `7040a2f76c08115ee2218f2f4c031594` | `199ce5f100b7ee2264a3ac11c5afb6cbc8181d8438cd2e8e254ad8b58fa87c5f` |
| `H1_DE_rep1` | `ENCFF712CBL` | 1,145,706,817 | `5380b78ca42566e7491bc5cd5f2c52c5` | `7812a23a69dd1b90c7174455500a41fbf9119d877153745dd72bd503056adef2` |
| `H1_DE_rep2` | `ENCFF731HST` | 925,643,555 | `df44a9c196a15d606443858ea666c528` | `d63f0d30f15886a4fe41a8d257d0fc7d78583dfd3aceb16bd47f4f3238ef7ab6` |
| `H1_DE_rep3` | `ENCFF235QXW` | 1,145,241,961 | `5433998ce03951e4a82047719d4093bd` | `5125ec0810455ead316390add25f11050062042cadc15f2ab68df574fa177ab9` |

## Software & Package Versions
- **Frozen benchmark run (2026-12-04):** `Salmon` `1.10.1` (`--validateMappings --gcBias --seqBias --dumpEqWeights --numBootstraps 30`, transcriptome-only `k = 31` index without genome decoys), `R` `4.2.2`, `tximport` `1.26.1`, `DESeq2` `1.38.3`, `fishpond` (`Swish`) `2.4.1`, `minimap2` `2.24-r1122`, `samtools` `1.16.1`, `gffread` `0.12.7`, `pysam` (Python 3.11).
- **Latest upstream releases verified (2026-12-20):** `Salmon` `2.14.0`, `tximport` `1.42.0`, `DESeq2` `1.54.2`, `fishpond` `2.20.0`. The 0/14,952 unique-fragment overlap on `KAT7` `ENST00000424009.6` is a structural property of GENCODE v38 exon/UTR sharing across 100 bp reads rather than a version-specific bug.

## Primary Literature Citations (Crossref-Verified)
- Pardo-Palacios, F. J. et al. (2024). *Nature Methods* 21(7):1349–1363. https://doi.org/10.1038/s41592-024-02298-3
- Patro, R. et al. (2017). *Nature Methods* 14(4):417–419 (`Salmon`). https://doi.org/10.1038/nmeth.4197
- Soneson, C., Love, M. I. & Robinson, M. D. (2016). *F1000Research* 4:1521 (`tximport`). https://doi.org/10.12688/f1000research.7563.2
- Love, M. I., Huber, W. & Anders, S. (2014). *Genome Biology* 15(12):550 (`DESeq2`). https://doi.org/10.1186/s13059-014-0550-8
- Zhu, A. et al. (2019). *Nucleic Acids Research* 47(18):e105 (`Swish`/`fishpond`). https://doi.org/10.1093/nar/gkz622
- Frankish, A. et al. (2021). *Nucleic Acids Research* 49(D1):D916–D923 (`GENCODE`). https://doi.org/10.1093/nar/gkaa1087
- Li, H. (2018). *Bioinformatics* 34(18):3094–3100 (`minimap2`). https://doi.org/10.1093/bioinformatics/bty191

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/short-read-isoform-sign-reversals/
- **Lixiviant Workflows:**
  - `expression.isoform`: https://lixiviant.ai/docs/modules/expression/isoform/
- **Upstream Baseline Tools:** `Salmon` v1.10.1 frozen / v2.14.0 latest (`https://github.com/COMBINE-lab/salmon`), `tximport` v1.26.1 frozen / v1.42.0 latest (`https://bioconductor.org/packages/tximport`), `DESeq2` v1.38.3 frozen / v1.54.2 latest (`https://bioconductor.org/packages/DESeq2`), `fishpond` (`Swish`) v2.4.1 frozen / v2.20.0 latest (`https://bioconductor.org/packages/fishpond`), `minimap2` v2.24-r1122 (`https://github.com/lh3/minimap2`)
- **Primary Dataset & License:** Pardo-Palacios et al. (2024), ENCODE LRGASP `ENCSR588EJX`, `ENCSR266XAJ`, `ENCSR271KEJ`, `ENCSR127HKN` (`https://www.encodeproject.org/experiments/ENCSR588EJX/`, DOI `https://doi.org/10.1038/s41592-024-02298-3`, ENCODE External Data Use Policy `https://www.encodeproject.org/about/data-use-policy/`)
