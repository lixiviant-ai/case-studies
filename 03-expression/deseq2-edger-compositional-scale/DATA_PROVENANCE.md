# Data Provenance & License Ledger

## Primary Spike-In Benchmark (`GSE155000`)

* **Study:** Zimmerman, M. W., Durbin, A. D., He, S., Oppel, F., Shi, H., Tao, T., Li, Z., Berezovskaya, A., Liu, Y., Zhang, J., Young, R. A., Abraham, B. J., & Look, A. T. (2021). *Retinoic acid rewires the adrenergic core regulatory circuitry of childhood neuroblastoma.* **Science Advances**, 7(43), eabe0834.
* **DOI:** `https://doi.org/10.1126/sciadv.abe0834` (verified via Crossref REST API).
* **Open-Access License:** Creative Commons Attribution 4.0 International (**CC BY 4.0**), `PMC8528416`.
* **NCBI GEO Accession:** `GSE155000` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155000`).
* **Samples Included (18 raw `htseq-count` integer count files, exact GEO sample accessions):**
  * `BE2C` (neuroblastoma zero-shift control): `GSM4693024`–`GSM4693026` (`5 µM` ATRA for 6 days, `n = 3`) and `GSM4693027`–`GSM4693029` (`DMSO`, `n = 3`).
  * `NBL-S` (ATRA-resistant neuroblastoma zero-shift control): `GSM4693030`–`GSM4693032` (`5 µM` ATRA for 6 days, `n = 3`) and `GSM4693033`–`GSM4693035` (`DMSO`, `n = 3`).
  * `NGP` (*MYCN*-amplified neuroblastoma): `GSM4693036`–`GSM4693038` (`5 µM` ATRA for 6 days, `n = 3`) and `GSM4693039`–`GSM4693041` (`DMSO`, `n = 3`).
* **Verbatim Pre-Lysis Cell-Number ERCC Protocol Verification (`PMC8528416`, Materials and Methods & GEO Sample Metadata):**
  > *"DMSO- and ATRA-treated cells were grown in triplicate using six-well plates and collected directly into TRIzol. ERCC spike-in RNA was diluted 1:10 in nuclease-free water and added directly to TRIzol lysates after being normalized to cell number as per the manufacturer's protocol (Life Technologies). Libraries were prepared using Illumina TruSeq stranded specific sample preparation kits from 500 ng of purified total RNA..."*
* **SHA-256 Verification:** Complete file sizes, official NCBI GEO HTTPS URLs, and SHA-256 digests for all 18 files are stored in `results/gse155000_sha256.json` and checked by `scripts/01_fetch_gse155000.py`. Full count matrices are fetched directly from NCBI GEO rather than committed to git; `results/ngp_spotlight_and_ercc_counts.csv` stores only a 36-row excerpt (15 endogenous spotlight genes + 21 detected ERCC transcripts from the CC BY 4.0 dataset) to support instant 5-second offline verification.
* **Lixiviant Workflow Coverage:** All three `GSE155000` cell lines (`NGP`, `BE2C`, `NBL-S`) were audited directly in `expression.audit.bulk` (`https://lixiviant.ai/docs/modules/expression/audit-bulk/`) under both unanchored `±2×` (`exposure_radius_log2 = 1.0`) and pre-lysis ERCC `anchors` regimes.
