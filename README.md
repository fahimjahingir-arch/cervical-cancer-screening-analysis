# Cervical cancer screening: test accuracy, skipped history questions, and STD history

[![tests](https://github.com/fahimjahingir-arch/cervical-cancer-screening-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/fahimjahingir-arch/cervical-cancer-screening-analysis/actions/workflows/tests.yml)

A reproducible biostatistics analysis of 858 patient records from a cervical cancer screening
clinic, asking which screening test actually detects disease, whether patients who decline to
answer history questions differ in risk, and whether reported STD history is associated with a
positive biopsy after adjustment.

**Course project, BME 335 (Engineering Probability and Statistics), UT Austin, Fall 2026.**
By **Evan Wisnoski, Fahim Jahingir and Mich Obia**. The analysis, figures and results are the work
the three of us submitted; the packaging in this repository (data download script, environment
files, automated checks, this README) was added afterwards and is dated accordingly.

> Observational data from a single hospital. These are **associations, not causal effects**, and
> nothing here is a screening recommendation or a measure of population-level diagnostic
> performance.

## Questions and findings

| | Question | Method | n | Finding |
|---|---|---|---|---|
| **RQ1** | Among patients with a positive biopsy, do cytology and Schiller differ in sensitivity? | Exact McNemar on the paired table; Newcombe interval for the paired difference; exact (Clopper–Pearson) intervals for each test | 55 biopsy-positive, 803 biopsy-negative | Schiller detected **48/55 (87.3%)**, cytology **18/55 (32.7%)**. Difference (cytology − Schiller) **−54.5 percentage points**, 95% CI −66.3 to −38.5, p = 1.5e−08. Specificity was **777/803 (96.8%)** for both. |
| **RQ2** | Is skipping the contraceptive or STD history question associated with biopsy positivity? | Fisher's exact test, reference group = answered both | 740 answered, 118 skipped either | **53/740 (7.2%)** positive among those who answered, **2/118 (1.7%)** among those who skipped. Conditional OR **0.22**, 95% CI 0.03 to 0.87, p = 0.024. |
| **RQ3** | Is STD history associated with biopsy positivity after adjusting for age and number of partners? | Multiple logistic regression, with spline linearity checks, VIF and Cook's distance | 739 complete cases, 52 positive | STD history adjusted OR **2.51**, profile-likelihood 95% CI 1.18 to 4.98, p = 0.012. Age and partner count were not significant. |

The clinically interesting result is RQ1: on this data the Schiller test found more than two and a
half times as many confirmed cases as cytology at the same specificity. RQ2 runs the other way
from the intuition that non-responders are higher risk, but it rests on **two** positive cases and
should not be read as evidence that skipping questions is protective.

## Figures

| | |
|---|---|
| ![Screening test accuracy](fig/fig1_accuracy.png) | **Figure 1.** Sensitivity and specificity of the three screening tests against biopsy, with 95% exact intervals. Schiller's sensitivity advantage over cytology is the widest gap in the study. |
| ![Skipped questions](fig/fig2_skipped.png) | **Figure 2.** Percentage with a positive biopsy among patients who answered both history questions versus those who skipped either, with 95% intervals. The skipped group contains only two positive cases, hence the very wide interval. |
| ![Adjusted odds ratios](fig/fig3_logistic.png) | **Figure 3.** Adjusted odds ratios from the logistic model on a log scale, with the line of no association marked. Only STD history separates from 1. |
| ![Linearity check](fig/figS1_linearity.png) | **Figure S1.** Empirical log-odds of a positive biopsy by age quintile and by partner count, supporting the linear terms used in the model. |

## Data

858 patients and 36 variables from Hospital Universitario de Caracas, Venezuela.

Fernandes, K., Cardoso, J., & Fernandes, J. (2017). *Cervical Cancer (Risk Factors)* [Dataset].
UCI Machine Learning Repository. <https://doi.org/10.24432/C5Z310>. Licensed **CC BY 4.0**.

The CSV is not committed: it is row-level health data and the analysis should start from the
official copy. `scripts/get_data.py` downloads it and verifies its SHA-256. The file contains no
names, identifiers or dates. See [`data/README.md`](data/README.md) for provenance, checksum and
schema notes. **The dataset licence is separate from any licence covering the code here.**

Unanswered items are recorded as `?` and read as missing. They are never recoded as "no", no
records were dropped, and each question uses complete cases for its own variables.

## Reproduce

```bash
pip install -r requirements.txt
Rscript scripts/setup_r.R                               # installs ggplot2 and systemfonts
python scripts/get_data.py                              # downloads and checksums the CSV
Rscript R/analysis.R data/risk_factors_cervical_cancer.csv   # writes out/results.txt and fig/*.png
python py/verify.py data/risk_factors_cervical_cancer.csv    # independent re-computation
pytest -q tests                                         # synthetic-data tests, no download needed
```

`py/verify.py` recomputes 30 reported quantities with a different library and **exits non-zero if
any disagrees** with the value R produced. It deliberately does *not* claim to reproduce the
regression confidence intervals or the spline linearity statistics, because R and statsmodels make
different choices there; both are printed and explained in the script's output.

The whole analysis was re-run on a different OS and R version starting from the official download.
Everything matched except one rank-sum test statistic in its last digit.
[`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) records this in full.

## Limitations

- **Single centre.** One hospital in Caracas; the case mix and screening practice may not
  generalise.
- **Few positive events.** 55 positive biopsies overall and 52 in the adjusted model, with 17
  events per predictor. RQ2 rests on two positives in the skipped group, so its interval is very
  wide and the estimate is unstable.
- **Missingness is probably informative.** Whether a patient answers a question about
  contraception or STDs is unlikely to be random, so complete-case analysis can induce selection
  bias. That is the subject of RQ2 rather than something RQ2 overcomes.
- **Reference standard.** Biopsy is treated as truth, but it is not performed at random, so
  sensitivity and specificity here are conditional on who got a biopsy and are not population
  screening performance.
- **Residual confounding.** The model adjusts for age and partner count only.
- **Exploratory, no correction for multiple comparisons, and no external validation.**

## Attribution and licence

Please keep all three authors credited in any reuse. **No code licence has been added yet:** the
analysis is jointly authored, so a licence needs the agreement of all three of us rather than a
unilateral choice. Until then the code is "all rights reserved" by default. The dataset is CC BY
4.0 from UCI and is covered by its own terms.

Generative AI tools were used to assist with packaging this repository for publication; the
analysis, statistical choices and results are the authors' own.
