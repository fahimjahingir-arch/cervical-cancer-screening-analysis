# Data

This analysis uses the **Cervical Cancer (Risk Factors)** dataset: 858 patient records and 36
variables collected at Hospital Universitario de Caracas, Caracas, Venezuela.

- **Source:** UCI Machine Learning Repository, dataset 383
  <https://archive.ics.uci.edu/dataset/383/cervical+cancer+risk+factors>
- **Citation:** Fernandes, K., Cardoso, J., & Fernandes, J. (2017). *Cervical Cancer (Risk
  Factors)* [Dataset]. UCI Machine Learning Repository. <https://doi.org/10.24432/C5Z310>
- **Introductory paper:** Fernandes K., Cardoso J. S., Fernandes J. (2017). Transfer Learning with
  Partial Observability Applied to Cervical Cancer Screening. *Iberian Conference on Pattern
  Recognition and Image Analysis.*
- **Dataset licence:** Creative Commons Attribution 4.0 International (CC BY 4.0),
  <https://creativecommons.org/licenses/by/4.0/legalcode>. Sharing and adaptation are permitted
  with attribution. **The dataset licence is separate from the licence covering the code in this
  repository.**

The CSV is **not committed here**. It is row-level health data, and the analysis should start from
the official copy rather than a second-hand one. Download it with:

```bash
python scripts/get_data.py            # writes data/risk_factors_cervical_cancer.csv
```

The script verifies this checksum and refuses to continue if it does not match:

```
sha256  8df193ad5c9ff4288fb4c401eef70dcd2cbda404ce7f82ac74c68cfc960ab063
size    102059 bytes
rows    858 records + 1 header, 36 columns
```

## Contents and privacy

The file contains no names, identifiers, record numbers or dates: every column is an age, a count,
a yes/no history item, or one of the four test results (Hinselmann, Schiller, cytology, biopsy).
Unanswered questions are recorded as `?` and are read as missing; they are never recoded as "no".

## A note on two byte-identical-looking copies

The copy submitted with the course project writes unanswered items as empty fields rather than
`?`, so it differs byte-for-byte from the official download (98,437 vs 102,059 bytes) while
containing exactly the same values. Both parse to the same 858 x 36 table. This repository
standardises on the official file.
