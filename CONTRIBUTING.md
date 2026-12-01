# Publishing a case study

Copy [_template/](_template/) into the primary module directory and give it a descriptive study slug. Use one canonical directory for a cross-module study. Apply every relevant module keyword to its website article and link back to the same directory. Open a pull request when the study and its companion materials can be reviewed together.

1. State the practitioner’s question, the unit of observation and the decision a reader can make from the comparison.
2. Record the dataset authors, accession, version, download URL, date and file hashes. Check the terms for the specific files and public derived outputs. Keep source data at the publisher.
3. Run a credible baseline on the same subset. Pin the tool version, options, units, denominators and exclusions. Explain differences in assumptions.
4. Include the public workflow ID, version, public input roles and declared options in `lixiviant_request.json`. Use logical filenames in place of account-specific upload identifiers.
5. Trace each reported number and row to the checked results before publication. Record uncertainty or abstention and the most informative follow-up observation. Show where both approaches agree.
6. Export only the rows and columns readers need to check the comparison, subject to the data terms. Keep raw service responses, logs, private datasets, credentials and internal implementation details out of the public repository.
7. Include a legible two-panel figure where the comparison supports it. Label units, sample counts, comparator and source, and provide alt text and an equivalent table.
8. Reproduce the baseline from a clean directory using the cited files. Review the staged files, spreadsheet cells and image metadata for unintended disclosure.
9. Link the published article and case directory to each other. Add an index entry with the question, dataset, baseline, finding and article link. The case belongs under each relevant website filter.
10. Record material corrections in the case README with the date, affected rows and effect on the conclusion. Readers can reach [contact@lixiviant.ai](mailto:contact@lixiviant.ai).

The template contains column headers and authoring prompts. Replace them with the verified study before publishing an article.
