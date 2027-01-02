# VCF Conversion Review Form

Record where each VCF and FASTA input originated and what each check actually establishes. Keep private sample identifiers, clinical loci, and raw file paths inside your authorized review environment, copying only approved summaries into public notes.

## Filled Example for the Chromosome 20 Exercise

We compared a one-to-one export of 186 biallelic substitutions against their original keyed source sites (`src001` through `src221`). The upstream source was a `VCFv4.1` test file with 221 `PASS` records from Google DeepVariant commit `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7`. We excluded 34 biallelic non-SNV rows and 1 multiallelic row by rule before emitting a sites-only `VCFv4.2` projection (`QUAL`, `FILTER`, and `INFO` set to `.`). Contig `chr20` was mapped explicitly to contig `20` for the masked `hs37d5` test FASTA (62,925,380 `N` bases and one 100,140-bp `A/C/G/T` window).

Importing zero-based BED starts directly as one-based VCF `POS` moved all 186 variants one base left. Of those 186 shifted rows, 145 failed the submitted REF lookup while 41 matched both the shifted position and their original source position. Running `trace_snvs.py` by stable source key exposed 41 moved positions and 145 missing rows in `left_retained`. We rejected the filtered export, regenerated all 186 rows from the preserved BED sidecar (`POS = start0 + 1`), and verified byte-identical recovery (`703032debd6b5ab52ffef46f71a14d13badb93aff7aa2e79d6b7158af6bb0ca9`) with `"unchanged=186"` on `trace_snvs.py`. This finding applies to the constructed sites-only export and makes no assessment of biological call accuracy or discarded genotypes.

## Blank Review Form

| Record | Your Evidence |
| :--- | :--- |
| Intended decision and scope | State where this VCF will be used and which record types or fields sit outside scope. |
| Authoritative source | Record file identity, VCF version, assembly build, caller or exporter version, and export date. |
| Supplied FASTA | Record reference identity, SHA-256 digest, contig lengths, masking status, and fresh `.fai` index. |
| Identity mapping | Record stable source key, ALT index, verified contig alias evidence, and duplicate handling. |
| Expected transformation | State whether this is a same-build export or an assembly lift, naming the coordinate rule and chain file. |
| Input scope | Record total source rows, selected rows, and explicit counts for each exclusion rule. |
| Validation | Record tool versions, reference input, file status, first failure, matched, mismatched, unassessable, and uninspected counts. |
| Conversion review | Record unchanged, legitimately transformed, unexplained changes, missing, unexpected, unmapped, and ambiguous rows. |
| Rebuild | Record preserved upstream inputs, corrected conversion rule, output SHA-256 digests, and key-trace results. |
| Decision | State whether to proceed within scope, rebuild from source, quarantine, or mark unresolved, plus what evidence would change the call. |
| Reviewer | Record review date, reviewer identifier, and independent replay or companion log reference. |

For a one-to-one same-assembly SNV export, require the total source-key count to equal unchanged plus changed plus missing keys, and require the target-key count to equal unchanged plus changed plus unexpected keys. Separate intended edits from conversion defects by checking the documented rule. For multiallelic splits, merges, or genuine liftover, use `templates/reconciliation.tsv` with explicit allele multiplicities instead of `trace_snvs.py`, and never count an uninspected row as a match.
