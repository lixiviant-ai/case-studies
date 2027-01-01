# What to keep with a paired ranking

> Could you send the signed change for every measured feature in each matched pair, with consistent pair keys and order, the contrast direction, scale, preprocessing and assignment rule? Please include the tested universe, pathway definitions, admissible identifier alternatives and the ranking file with the settings that produced it.

Use your institution’s approved local storage and transfer process. Keep personal identifiers out of working files. These are internal analysis records. The constructed example uses only imaginary features and pair keys.

## Essential checks before combining tables

| Keep | Check |
|---|---|
| One signed effect per feature and independent unit | Record what was paired, treatment minus comparator or the reverse, and how repeated measures were handled. Keep the units and transformation. |
| Ordered, pseudonymous pair keys | Confirm that the same key means the same donor in every row. Check the source joins, duplicates, missingness and order. Never sort individual rows by their effects. |
| Assignment protocol and blocks | Identify what could have been swapped under the null, with which probabilities. Pairing alone does not establish exchangeability. |
| Transformation and QC record | Retain any source inputs needed to redo selection or normalization under reassignment. Log missing values and exclusions. A missing effect is different from an observed zero. |
| Complete scoring universe | Preserve all eligible rows for reranking, the signed score formula, ties, precision, versions, seed and preprocessing choices. |
| Gene sets and identifiers | Save versioned membership files, feature-to-gene candidates and joint constraints. Record the evidence for excluded alternatives. |
| Analysis question | Fix the focal statistic, tail rule, family, multiplicity method and threshold. Record what is descriptive and what is inferential. |

## One minute of triage

- A ranked list plus pathway membership and settings permits a ranked enrichment replay.
- One prespecified linear pathway sum test can use its signed donor totals if the sign law is justified.
- Changing membership or reconstructing per-gene profiles needs the aligned rows.
- Reranking after a donor flip needs the other scored genes too.
- A model with other covariates or restrictions may require the original design matrix and samples.

If the signed individual columns are gone, document that limit in the report. Do not attempt to invent the missing correspondence.

