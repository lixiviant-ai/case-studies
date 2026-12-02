# Reproduce the count and expression check

From the study directory, use Python 3.11.0 and a clean virtual environment. Install the dependencies, download the [medium-panel H5AD archive](https://zenodo.org/records/12517650/files/Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz?download=1) into this directory and run the commands below. The count script checks the decompressed SHA-256 before reading any cells.

```sh
python -m pip install -r baseline/requirements.txt
python -c "import gzip,shutil; src=gzip.open('Replogle_Saunders_PerturbRPE1_All_75cutoff_QC_MedGeneSet_Filtered.h5ad.gz','rb'); dst=open('screen.h5ad','wb'); shutil.copyfileobj(src,dst); dst.close(); src.close()"
python baseline/enumerate_cells.py screen.h5ad output
python baseline/compare_expression.py screen.h5ad output
python figures/render.py
```

The first command after decompression writes the file and arm totals plus the full target-by-GEM-group-by-guide-count cross-tab. Compare `output/eligibility.csv` with the independent rows of [the coverage table](../results/comparison_summary.csv). Inclusion accepts single calls and annotated same-group pairs among the three named groups. Exclusion accepts only single calls. Every in-scope call in this file is a pair.

The expression check uses the raw spliced layer, including zero observations. The two reported genes are ANKRD17 and ANLN. For each of the two target arms, it uses every GEM group with at least 24 cells in the target and in the shared control. It reports the within-group arithmetic mean difference and natural-log target/control ratio, and pools the log ratios with a conventional random-effects meta-analysis. Compare `output/expression.csv` with [the four published estimates](../results/expression_summary.csv), rounded to eight decimal places. The script tests no biological hypothesis.
