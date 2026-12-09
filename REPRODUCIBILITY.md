# Reproducibility record

The submitted analysis was re-run from scratch on a different machine, operating system and R
version, starting from the official UCI download rather than the copy bundled with the course
submission. This file records exactly what matched and what did not.

## Environments

| | Original submission | Independent re-run |
|---|---|---|
| Date | 2026-11-27 | 2026-12-08 |
| OS | Ubuntu 24.04.5 LTS | Windows 11 |
| R | 4.3.3 | 4.6.1 |
| ggplot2 | 3.4.4 | 4.0.3 |
| Python | 3 (pandas, scipy, statsmodels) | 3.13 (see `requirements.txt`) |
| Data file | copy bundled with the submission | official UCI download, checksum verified |

## What matched

Every statistic in `out/results.txt` reproduced exactly, including all counts, the paired 2x2
table (17 / 1 / 31 / 6), sensitivity and specificity with exact intervals, the Newcombe paired
difference (−0.545, 95% CI −0.663 to −0.385), exact McNemar (p = 1.54e−08), the Fisher odds ratio
(0.22, p = 0.024), and the full logistic regression including profile-likelihood intervals
(STD history OR 2.507, 1.175 to 4.98, p = 0.0118).

The Python cross-check (`py/verify.py`) compares 30 of those values against the numbers R
produced and exits non-zero on any mismatch. Current result: **all 30 match within tolerance**
(`out/verify_python_rerun.txt`).

## What did not match

**One statistic differs, in the last digit of a test statistic:** the Wilcoxon rank-sum
comparison of age between respondents and non-respondents gives **W = 53280** under R 4.3.3 and
**W = 53281** under R 4.6.1. The p-value is 1.2e−04 in both. Re-running R 4.6.1 against *both*
copies of the CSV gives 53281, so the difference comes from the R version, not from the data.

**Two quantities are not expected to match and are reported rather than asserted:**

- *Regression confidence intervals.* R reports profile-likelihood intervals (1.175 to 4.98 for the
  STD odds ratio); statsmodels reports Wald intervals (1.226 to 5.126). With 52 events these
  genuinely differ, and the profile interval is the more trustworthy of the two. The original
  Python script claimed to verify "every number", which was not accurate; that claim has been
  corrected and the difference is now stated in the script's own output.
- *The linearity check.* R uses `splines::ns()`, the Python script uses patsy's `cr()` basis with
  different knot placement, so the likelihood-ratio statistics differ (age p = 0.682 vs 0.777;
  partners p = 0.718 vs 0.350). Only the conclusion is compared, and both agree that there is no
  evidence of non-linearity. The script fails if Python's version ever contradicts that.

## Changes made during packaging

These were made after the course submission and do not alter any reported result:

1. **Font fallback.** The figures were drawn with Carlito, which is not installed on Windows or on
   bare CI images. The script now picks the first available font from Carlito, Calibri, DejaVu
   Sans, Arial, Helvetica and otherwise uses the device default, announcing its choice.
2. **Wilson interval clamp.** Floating-point rounding let the upper bound reach 1 + 2e−16 when
   every observation is a success. The bound is now clamped to [0, 1]. The reported intervals are
   far from that boundary and are unchanged.
3. **Verification rewritten** to compare against hard-coded R values with declared tolerances
   instead of printing numbers for a human to eyeball.
4. **Data retrieval** moved to `scripts/get_data.py`, which verifies a SHA-256 checksum. The
   row-level CSV is no longer committed.

The committed figures and `out/*.txt` are the files produced for the course submission. They were
kept rather than overwritten so the record of what was submitted stays intact.
