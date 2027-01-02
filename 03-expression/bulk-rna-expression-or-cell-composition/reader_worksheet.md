# My bulk marker rose. What does that let me say?

Use one copy per marker and comparison, and keep sensitive inputs local. A two-component sensitivity check takes only five linear quantities and runs offline with `boundary.py` and `paired_change.py`.

## 1. State the question

| Item | Record for this comparison |
| :--- | :--- |
| Population, tissue, comparison, and time points | |
| Target estimand (whole-sample RNA, within-population RNA, cell frequency, or copies per cell) | |
| Gene ID (e.g. `ENSG00000153563.15`), assay, linear units (TPM or linear counts), and denominator | |
| Independent experimental unit and count per group | |
| Secondary cell types expressing the marker (e.g. natural killer cells for `CD8A`) | |

Use comparable linear quantities throughout. A log fold change alone cannot supply the five inputs to `boundary.py`, and physical cell frequency alone cannot supply an RNA share when recovered RNA per cell differs across populations (see Monaco et al. 2019). Establish statistical evidence for a group difference separately.

## 2. Enter the evidence

| Input | Low | High | Source or assumption |
| :--- | ---: | ---: | :--- |
| Initial bulk signal `Y0` | | | |
| Final bulk signal `Y1` | | | |
| Initial target RNA share `w0` | | | |
| Final target RNA share `w1` | | | |
| Paired RNA share gain `w1 - w0` (optional; only with shared calibration evidence) | | | |
| Common background level `B` per unit of background RNA | | | |

Verify 4 assumptions before interpreting the bounds: whether the same calibration constrains both observations, whether background B stays constant, whether deconvolution excluded the target gene (`CD8A` and `CD8B`) from share fitting, and whether an omitted population (such as natural killer cells) contributes signal. Record the strongest objection to these 4 assumptions beside the table above.

## 3. Test the direction

For each observation, compute X = B + (Y - B) / w and compare the minimum and maximum admissible X1 / X0 ratio across all 2^5 endpoint combinations in `boundary.py`. When supplying a range for the common background B, keep B identical at both observations. When shared calibration supports bounding the paired change `w1 - w0`, add `--change lo,hi` in `paired_change.py`.

Worked example from the fixed-background `TIL10` illustration comparing marginal bounds (7–13% and 27–33%, unresolved) against adding a 17–23 percentage point paired gain bound (decrease):

```sh
python -B boundary.py --y0 55.614927298083906 --y1 122.493527536205238 --w0 0.08,0.12 --w1 0.28,0.32 --b 1.99249727130834
python -B boundary.py --y0 55.614927298083906 --y1 122.493527536205238 --w0 0.07,0.13 --w1 0.27,0.33 --b 1.99249727130834
python -B paired_change.py --y0 55.614927298083906 --y1 122.493527536205238 --w0 0.07,0.13 --w1 0.27,0.33 --b 1.99249727130834 --change 0.17,0.23
```

The first command yields a compatible multiplier range of 0.5631 to 0.9633 (decrease). Widening the marginal share intervals to 7–13% and 27–33% yields 0.4780 to 1.0816 (unresolved). Adding `--change 0.17,0.23` in `paired_change.py` excludes every increase, with even the tightest corner (13% to 30%) giving 0.9739×. Supply all five options together in `boundary.py` (or all six, including `--change`, in `paired_change.py`), using strictly positive fractional shares in (0, 1] (for example 10% is 0.10).

- Both endpoints strictly above 1 indicate a conditional increase under these declared input bounds.
- Both endpoints strictly below 1 indicate a conditional decrease under these declared input bounds.
- An interval spanning 1 alongside other values leaves direction unresolved; an exact singleton at 1 forces equality under the fixed assumptions.
- A potentially absent population (0% share), changing background B, incompatible reference envelope, or non-linear scale requires another analysis; never use relative TPM bounds to claim absolute copies per physical cell.

## 4. Document the decision

| Decision record | Entry |
| :--- | :--- |
| Compatible multiplier range (`lo` to `hi`) | |
| Admissible explanation at the low end | |
| Admissible explanation at the high end | |
| Result after adding a justified paired gain bound (if available) | |
| Result after allowing the most plausible omitted population | |
| Measurement or bound most likely to resolve ambiguity | |
| Supported whole-sample claim | |
| Conditional within-population claim (with explicit assumptions) | |

These `boundary.py` and `paired_change.py` intervals capture deterministic sensitivity under declared input bounds with zero sampling jitter; biological replicate uncertainty requires a separate count-level model such as DESeq2 or `expression.audit.bulk`.
