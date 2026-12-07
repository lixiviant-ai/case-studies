# HG002 Callset Equivalence, Phasing & Resolving Assay Design — Companion Kit

**Article:** https://lixiviant.ai/analyses/hg002-callset-equivalence-and-phasing/  
**Sample & Assembly:** NIST GIAB `HG002` (`NA24385`), `GRCh38` (273 Challenging Medically Relevant Genes, `CMRG v1.00`)  
**Workflows:** `variant.compare_callsets`, `sequence.phase-haplotypes.v1`, `sequence.design-window-seeds.v1`, `variant.design_distinguishing_assay`

## 10-Second Local Verification (Python 3 Standard Library Only)

Run the standalone verifier from this folder—zero third-party packages required:

```bash
python3 verify_hg002_witnesses.py
```

The script independently checks all three empirical claims directly against the bundled `GRCh38` reference slices and public `T2T-HG002-Q100` / `PacBio HiFi` evidence in `inputs/hg002_showcase_witnesses.json`:

1. **False row discordance (`PRKCG`, `KMT2C`, `FXN`):** Applies `DeepVariant 1.5.0` and `GATK 4.2.5.0` variant edits directly to `GRCh38`, confirming 0 shared post-normalization VCF rows yet identical diploid DNA SHA-256 digests matching `T2T-HG002-Q100`.
2. **Strict subsets hidden by binary matching (`PKN3` & `DOK7`):** Checks both unmodified raw VCFs in `PKN3` (`DeepVariant` 1 diploid pair vs. `GATK4` 2 pairs) and `WhatsHap`-phased `DeepVariant` (1 pair) vs. unphased `GATK4` (16 pairs) across 5 concordant coding heterozygotes in `DOK7` (`chr4:3,492,850–3,493,400`, 15 excluded diploid sequences).
3. **False row concordance (`GALT`, `ZNF469`, `ECHS1`):** Confirms exact short-read phasing ties (0 bridging reads; 0 mismatch penalty for both *cis* and *trans*) across three autosomal-recessive coding pairs—`GALT` (`p.Leu218=` + `p.Asn314Asp`, 46 HiFi reads ⇒ *cis*, Los Angeles `D1` haplotype), `ZNF469` (`p.Leu2698Gln` + `p.Arg3442Thr`, 23 HiFi reads ⇒ *trans*), and `ECHS1` (`p.Thr75Ile` + `p.Val11Ala`, 15 HiFi reads ⇒ *cis*)—matching `T2T-HG002-Q100`.

## Companion Files

| File | Description |
| :--- | :--- |
| `verify_hg002_witnesses.py` | Zero-dependency Python 3 deterministic witness verifier (3 checks across 8 genes). |
| `inputs/hg002_showcase_witnesses.json` | Exact `GRCh38` window sequences, `DeepVariant` / `GATK4` / `T2T-Q100` variant records, HGVS annotations, and `PacBio HiFi` read counts for `PRKCG`, `KMT2C`, `FXN`, `PKN3`, `DOK7`, `GALT`, `ZNF469`, and `ECHS1`. |
| `callset_window_comparison.csv` | Complete 463-window callset-equivalence table comparing `bcftools norm`, `bcftools isec`, `rtg vcfeval`, Lixiviant `variant.compare_callsets`, and `T2T-HG002-Q100 v5.0q`. |
| `cmrg_phasing_audit_summary.csv` | Complete 372-pair phasing-audit table comparing `WhatsHap 2.8`, Lixiviant `sequence.phase-haplotypes.v1` (slack-0 and Q30-locked tiers), and `T2T-HG002-Q100 v5.0q` across 70 multi-het coding `CMRG` genes (369 verified + 3 over the 256-row connected-group limit in `GCSH`). |
| `amplicon_design_summary.csv` | Multi-block whole-gene gap-bridging designs (`INPP5E`, `ZNF469`, `NACA`, `SOHLH1`) and single-pair clinical designs (`GALT`, `ECHS1`, `KCNV2`) with uniform amplicon-length relative costs and single-molecule `PacBio HiFi` confirmations. |
| `figures/hg002-equivalence-phasing-hero.png` | Figure 1: `PRKCG` false discordance (left) vs. `GALT` / `ZNF469` false concordance (right). |
| `figures/hg002-cmrg-audit-summary.png` | Figure 2: 273-gene `CMRG` summary across 120 mutually discordant windows (left) and 369 verified coding pairs (right). |
| `DATA_PROVENANCE.md` | Source URLs, licenses, exact file sizes, and SHA-256 digests for all public upstream inputs. |
