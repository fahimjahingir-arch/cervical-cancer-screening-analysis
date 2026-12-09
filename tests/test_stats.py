"""Tests for the statistics used in py/verify.py.

These run on small synthetic inputs with answers that can be derived by hand or from a second
library, so they need neither the patient data nor a network download.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from scipy.stats.contingency import odds_ratio

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("verify", ROOT / "py" / "verify.py")
verify = importlib.util.module_from_spec(spec)
sys.modules["verify"] = verify
spec.loader.exec_module(verify)


def test_wilson_interval_known_value():
    # Wilson 95% interval for 1 success in 10, textbook value ~0.018 to 0.404
    lo, hi = verify.wilson(1, 10)
    assert lo == pytest.approx(0.0179, abs=1e-3)
    assert hi == pytest.approx(0.4042, abs=1e-3)


def test_wilson_interval_is_inside_unit_range_at_extremes():
    for x, n in [(0, 20), (20, 20), (1, 3)]:
        lo, hi = verify.wilson(x, n)
        assert 0 <= lo <= hi <= 1


def test_exact_mcnemar_matches_binomial_tail():
    # with b=1, c=31 discordant pairs the exact test is a two-sided binomial test at p=0.5
    p = stats.binomtest(1, 32, 0.5).pvalue
    assert p == pytest.approx(1.5367e-08, rel=1e-3)


def test_mcnemar_is_symmetric_in_discordant_counts():
    assert stats.binomtest(3, 20, 0.5).pvalue == pytest.approx(stats.binomtest(17, 20, 0.5).pvalue)


def test_paired_difference_is_zero_when_tests_agree():
    # a synthetic paired table with no discordance: both tests flag the same 10 of 20 cases
    a, b, c, d = 10, 0, 0, 10
    n = a + b + c + d
    assert (a + b) / n - (a + c) / n == 0.0
    assert stats.binomtest(b, max(b + c, 1), 0.5).pvalue == 1.0


def test_paired_difference_recovers_known_gap():
    # test 1 positive in 18 of 55, test 2 in 48 of 55 -> difference -0.545
    a, b, c, d = 17, 1, 31, 6
    n = a + b + c + d
    assert n == 55
    assert round((a + b) / n - (a + c) / n, 3) == -0.545


def test_fisher_odds_ratio_on_a_known_table():
    # a 2x2 with a strong association: OR well above 1 and a small p-value
    table = [[10, 2], [3, 15]]
    r = odds_ratio(table, kind="conditional")
    assert r.statistic > 5
    assert stats.fisher_exact(table)[1] < 0.01


def test_fisher_is_nonsignificant_for_an_even_table():
    assert stats.fisher_exact([[5, 5], [5, 5]])[1] == 1.0


def test_logistic_regression_recovers_a_planted_effect():
    import statsmodels.formula.api as smf

    rng = np.random.default_rng(0)
    n = 4000
    x = rng.integers(0, 2, n)
    age = rng.normal(30, 8, n)
    logit = -3.0 + np.log(2.5) * x + 0.0 * age
    y = rng.binomial(1, 1 / (1 + np.exp(-logit)))
    df = pd.DataFrame({"bx": y, "std": x, "age": age})
    fit = smf.logit("bx ~ std + age", df).fit(disp=0)
    assert float(np.exp(fit.params["std"])) == pytest.approx(2.5, rel=0.25)
    assert fit.pvalues["std"] < 0.01
    assert fit.pvalues["age"] > 0.05


def test_reference_values_cover_every_checked_quantity():
    # guards against a check being added without a reference value, which would raise at runtime
    src = (ROOT / "py" / "verify.py").read_text(encoding="utf-8")
    checked = set()
    for line in src.splitlines():
        if 'check("' in line:
            checked.add(line.split('check("')[1].split('"')[0])
    templated = {f"{p}_{s}" for p in ("hinselmann", "schiller", "cytology") for s in ("sens", "spec")}
    templated |= {f"{p}_{s}" for p in ("std", "age", "partners") for s in ("or", "p")}
    assert (checked - {"{key}_sens", "{key}_spec", "{key}_or", "{key}_p"}) <= set(verify.R_VALUES)
    assert templated <= set(verify.R_VALUES)


def test_reference_values_are_internally_consistent():
    v = verify.R_VALUES
    assert v["a"][0] + v["b"][0] + v["c"][0] + v["d"][0] == v["biopsy_pos"][0]
    assert v["answered_n"][0] + v["skipped_n"][0] == v["n"][0]
    assert v["answered_pos"][0] + v["skipped_pos"][0] == v["biopsy_pos"][0]
    assert v["rq3_events"][0] <= v["biopsy_pos"][0]
    assert v["rq3_n"][0] <= v["n"][0]
