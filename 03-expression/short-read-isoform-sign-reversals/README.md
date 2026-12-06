# Short-Read Isoform Sign Reversals — Companion Verification Package

**Benchmark:** ENCODE LRGASP Human Differentiation (`H1-hESC` vs. `H1-DE`, `n = 3` vs. `n = 3` split from identical RNA aliquots)  
**Reference:** Locked LRGASP GENCODE v38 + SIRVs (`lrgasp_gencode_v38_sirvs.gtf.gz`)  
**Lixiviant Workflow:** `expression.v2.isoform` ([API documentation](https://lixiviant.ai/docs/modules/expression/isoform/))

## 10-Second Verification (Base R Only, Zero Dependencies)

Verify directly on the `KAT7` (`ENST00000424009.6`) short-read equivalence-class matrix that two non-negative isoform abundance allocations (in normalized FPK units) produce opposite fold-change directions while matching all 20 observed short-read equivalence-class count envelopes (`max violation = 4.65e-10`):

```bash
Rscript verify_kat7_tie.R
```

Recompute the transcriptome-wide calibration table from `summary_isoform_audit.csv`:

```bash
python3 validate_longread_groundtruth.py --audit-csv summary_isoform_audit.csv
```

## Key Measured Results

| Cohort (`n = 2,668` PacBio-evaluable confident `DESeq2` calls) | Evaluable Calls | PacBio Direction Match | PacBio Sign Reversals | Reversal Rate |
| :--- | ---: | ---: | ---: | ---: |
| Lixiviant Sign-resolved (`74.7%` of all `4,554` calls) | 2,227 | **98.65%** | 30 | **1.35%** |
| Lixiviant Sign-unresolved (`25.3%` of all `4,554` calls) | 441 | 96.60% | 15 | **3.40%** (`2.52×`, Fisher `p = 0.0041`) |
| Pure structural tie (zero-noise subset) | 18 | 88.89% | 2 | **11.11%** (`8.25×`, Fisher `p = 0.0261`) |

- **`KAT7` (`ENST00000424009.6`, Exon-6-skipped isoform, chr17:+):**
  - `Salmon + tximport + DESeq2`: `log2FC = -1.02` (`padj = 3.10 × 10⁻¹⁴`), all 3 replicates down (`20.8 → 11.7 TPM`).
  - `Swish` (30 Salmon bootstraps): `log2FC = -1.02` (`q = 7.45 × 10⁻⁷`), also confident down.
  - Unique short-read equivalence classes: **`0` out of `14,952`** mapped fragments across all 6 Illumina libraries.
  - Lixiviant `expression.v2.isoform` (evaluated on Illumina short reads alone): **sign-unresolved**, admitting both downregulation (`617.2 → 0.0 FPK`) and upregulation (`205.1 → 315.0 FPK`, `+0.62 log2FC` short-read upper bound).
  - Matched PacBio Sequel II full-length reads (same RNA aliquots, reference-only GENCODE v38): **`log2FC = +0.82`** (`+0.88` exact full-splice-match across `14 → 42` exact 13-intron molecules, `SE ±0.44`; `6.97 → 12.52 CPM`), all 3 replicates up; isoform share triples from **`6.3%`** to **`19.3%`**, while total `KAT7` gene expression agrees across platforms (`Illumina -0.68`, `PacBio -0.81`).
- **Resolving assay guidance:** Across the `1,151` sign-unresolved calls, `expression.v2.isoform` identifies **`217` calls** resolvable via a targeted spanning splice-junction or exon assay (e.g., `GNAS` junction `chr20:58,889,046–58,895,612`), separated from multi-intron phasing loci like `KAT7`.

## Files Included

- `verify_kat7_tie.R`: Standalone base-R check confirming both opposite-sign `KAT7` allocations fit all 20 short-read equivalence-class count envelopes.
- `summary_isoform_audit.csv`: Complete 4,554-row table covering every confident `DESeq2` multi-isoform human protein-coding call, short-read identifiability status, `Swish` bootstrap statistics, and matched PacBio ground truth.
- `lixiviant_request.json`: Directly submittable public `expression.v2.isoform` (`role: "request"`) JSON manifest for `KAT7` (`ENST00000424009.6`), paired with options `{"schema": "lixiviant.expression.platform-isoform-request.v2"}`.
- `run_shortread_baseline.R`: Reproducible `tximport` + `DESeq2` + `Swish` baseline script.
- `validate_longread_groundtruth.py`: Reference-only PacBio validation and calibration script.
- `DATA_PROVENANCE.md`: Complete ENCODE accessions, MD5/SHA-256 digests, and software versions.

## Attribution & Licensing

Source sequencing reads and alignments are from the ENCODE / LRGASP consortium (Pardo-Palacios et al., *Nature Methods* 2024; `ENCSR588EJX`, `ENCSR266XAJ`, `ENCSR271KEJ`, `ENCSR127HKN`) under the ENCODE External Data Use Policy.
