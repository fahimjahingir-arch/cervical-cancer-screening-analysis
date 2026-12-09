# Cervical Cancer Screening: Test Accuracy, Skipped History Questions, and STD History

BME 335 (Engineering Probability and Statistics), UT Austin, Fall 2026
Evan Wisnoski, Fahim Jahingir, Mich Obia

![Screening test accuracy](fig/fig1_accuracy.png)

## Questions
1. Among biopsy-positive patients, do cytology (Pap) and Schiller differ in sensitivity? (paired design)
2. Is skipping the contraceptive or STD history questions associated with biopsy positivity?
3. Is STD history associated with biopsy positivity after adjusting for age and number of partners?

## Data
858 patients, 36 variables, Hospital Universitario de Caracas, Venezuela.
Source: Fernandes K, Cardoso JS, Fernandes J. *Cervical Cancer (Risk Factors)*. UCI Machine Learning Repository, 2017 (CC BY 4.0).

Cleaning: `?` (unanswered) is read as missing. No records were removed, because all values are possible. Missing answers are never recoded as "no". Each analysis uses complete cases for its own variables.

## Methods and results

| | Method | n | Main result |
|---|---|---|---|
| RQ1 | Exact McNemar test; Newcombe paired 95% CI; exact CIs for sensitivity and specificity | 55 biopsy+ / 803 biopsy− | Sensitivity: Schiller 87%, cytology 33%. Difference −54.5 points (95% CI −66.3 to −38.5), p < 0.001. Specificity 97% for both. |
| RQ2 | Fisher's exact test (reference = answered both) | 740 answered / 118 skipped | 7.2% vs 1.7% biopsy-positive; OR 0.22 (0.03 to 0.87), p = 0.024 |
| RQ3 | Multiple logistic regression; spline LRT linearity check, VIF, Cook's distance | 739 (52 biopsy+) | STD history adjusted OR 2.51 (1.18 to 4.98), p = 0.012 |

These are associations in an observational sample from one hospital, not causal effects.

## Reproduce
```bash
Rscript R/analysis.R data/risk_factors_cervical_cancer.csv   # writes out/results.txt and fig/*.png
python3 py/verify.py data/risk_factors_cervical_cancer.csv   # independent check of every number
```
R 4.3.3 with ggplot2; Python 3 with pandas, scipy, statsmodels.
