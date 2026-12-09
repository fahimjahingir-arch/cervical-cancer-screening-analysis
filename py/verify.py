"""Independent Python re-computation of the numbers reported by R/analysis.R.

Scope, stated honestly: most quantities are recomputed with a different library and compared
against the values R produced, to a declared tolerance. Two are *not* expected to match exactly,
because the two implementations make different statistical choices:

  * regression confidence intervals - R reports profile-likelihood intervals (confint.glm),
    statsmodels reports Wald intervals. These differ for small event counts, as here (52 events).
  * the linearity check - R uses splines::ns() and this script uses patsy's cr() natural cubic
    basis with different knot placement, so the likelihood-ratio statistics differ. Only the
    conclusion (no evidence of non-linearity) is compared.

Everything else - counts, contingency tables, sensitivity and specificity with exact intervals,
the paired difference and its Newcombe interval, exact McNemar, Fisher's exact test and its
conditional odds ratio, and the fitted logistic coefficients, odds ratios and p-values - is
compared numerically and the script exits non-zero if any check fails.

Usage: python py/verify.py [path/to/data.csv]
"""
import sys
from importlib.metadata import version

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
import statsmodels.formula.api as smf

# Values reported by R/analysis.R (out/results.txt), hard-coded so this is a real comparison
# rather than a re-print. Tolerances are absolute.
R_VALUES = {
    "n": (858, 0), "biopsy_pos": (55, 0),
    "hinselmann_sens": (0.455, 5e-4), "hinselmann_spec": (0.988, 5e-4),
    "schiller_sens": (0.873, 5e-4), "schiller_spec": (0.968, 5e-4),
    "cytology_sens": (0.327, 5e-4), "cytology_spec": (0.968, 5e-4),
    "a": (17, 0), "b": (1, 0), "c": (31, 0), "d": (6, 0),
    "sens_diff": (-0.545, 5e-4), "sens_diff_lo": (-0.663, 1e-3), "sens_diff_hi": (-0.385, 1e-3),
    "mcnemar_p": (1.54e-8, 1e-10),
    "answered_pos": (53, 0), "answered_n": (740, 0), "skipped_pos": (2, 0), "skipped_n": (118, 0),
    "fisher_or": (0.22, 5e-3), "fisher_p": (0.024, 5e-4),
    "rq3_n": (739, 0), "rq3_events": (52, 0),
    "std_or": (2.507, 5e-3), "std_p": (0.0118, 5e-4),
    "age_or": (1.023, 5e-3), "age_p": (0.1259, 5e-4),
    "partners_or": (0.971, 5e-3), "partners_p": (0.7637, 5e-4),
}

results, failures = {}, []


def check(name, value):
    """Record a recomputed value and compare it with what R reported."""
    results[name] = value
    expected, tol = R_VALUES[name]
    ok = abs(float(value) - expected) <= tol
    if not ok:
        failures.append(f"{name}: python {value!r} vs R {expected!r} (tolerance {tol})")
    print(f"  {'OK  ' if ok else 'FAIL'} {name:18s} python={value:<12.6g} R={expected:<12.6g}")
    return value


def wilson(x, n, z=1.959964):
    p = x / n
    m = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    # clamp: rounding can push the bound a few 1e-16 outside [0, 1] at x = 0 or x = n.
    # This never touches the reported numbers, which are far from the boundary.
    return max(0.0, m - h), min(1.0, m + h)


def main(path):
    d = pd.read_csv(path, na_values=["?"])
    print(f"versions: pandas {version('pandas')}, numpy {version('numpy')}, "
          f"scipy {version('scipy')}, statsmodels {version('statsmodels')}")
    print(f"data: {path}\n")

    print("Counts")
    check("n", len(d))
    check("biopsy_pos", int(d.Biopsy.sum()))
    pos, neg = d[d.Biopsy == 1], d[d.Biopsy == 0]

    print("\nRQ1 sensitivity and specificity (exact Clopper-Pearson intervals)")
    for col, key in [("Hinselmann", "hinselmann"), ("Schiller", "schiller"), ("Citology", "cytology")]:
        k = int(pos[col].sum())
        s = int((neg[col] == 0).sum())
        ci = stats.binomtest(k, len(pos)).proportion_ci(method="exact")
        ci2 = stats.binomtest(s, len(neg)).proportion_ci(method="exact")
        check(f"{key}_sens", round(k / len(pos), 3))
        check(f"{key}_spec", round(s / len(neg), 3))
        print(f"       {col}: sens {k}/{len(pos)} ({ci.low:.3f}-{ci.high:.3f}); "
              f"spec {s}/{len(neg)} ({ci2.low:.3f}-{ci2.high:.3f})")

    print("\nRQ1 paired comparison, cytology vs Schiller among biopsy-positive records")
    a = check("a", int(((pos.Citology == 1) & (pos.Schiller == 1)).sum()))
    b = check("b", int(((pos.Citology == 1) & (pos.Schiller == 0)).sum()))
    c = check("c", int(((pos.Citology == 0) & (pos.Schiller == 1)).sum()))
    dd = check("d", int(((pos.Citology == 0) & (pos.Schiller == 0)).sum()))
    n = a + b + c + dd
    p1, p2 = (a + b) / n, (a + c) / n
    l1, u1 = wilson(a + b, n)
    l2, u2 = wilson(a + c, n)
    phi = (a * dd - b * c) / np.sqrt((a + b) * (c + dd) * (a + c) * (b + dd))
    check("sens_diff", round(p1 - p2, 3))
    check("sens_diff_lo", round(p1 - p2 - np.sqrt((p1 - l1) ** 2 - 2 * phi * (p1 - l1) * (u2 - p2) + (u2 - p2) ** 2), 3))
    check("sens_diff_hi", round(p1 - p2 + np.sqrt((p2 - l2) ** 2 - 2 * phi * (p2 - l2) * (u1 - p1) + (u1 - p1) ** 2), 3))
    check("mcnemar_p", stats.binomtest(b, b + c, 0.5).pvalue)

    print("\nRQ2 skipped history questions")
    skip = d["Hormonal Contraceptives"].isna() | d["STDs"].isna()
    check("answered_pos", int(d.Biopsy[~skip].sum()))
    check("answered_n", int((~skip).sum()))
    check("skipped_pos", int(d.Biopsy[skip].sum()))
    check("skipped_n", int(skip.sum()))
    tab = [[int(d.Biopsy[skip].sum()), int((1 - d.Biopsy[skip]).sum())],
           [int(d.Biopsy[~skip].sum()), int((1 - d.Biopsy[~skip]).sum())]]
    r = odds_ratio(tab, kind="conditional")
    ci = r.confidence_interval()
    check("fisher_or", round(r.statistic, 2))
    check("fisher_p", round(stats.fisher_exact(tab)[1], 3))
    print(f"       conditional OR {r.statistic:.3f} ({ci.low:.3f}-{ci.high:.3f})")

    print("\nRQ3 adjusted logistic regression")
    x = d[["STDs", "Age", "Number of sexual partners", "Biopsy"]].dropna()
    x.columns = ["std", "age", "partners", "bx"]
    check("rq3_n", len(x))
    check("rq3_events", int(x.bx.sum()))
    f = smf.logit("bx ~ std + age + partners", x).fit(disp=0)
    for term, key in [("std", "std"), ("age", "age"), ("partners", "partners")]:
        check(f"{key}_or", round(float(np.exp(f.params[term])), 3))
        check(f"{key}_p", round(float(f.pvalues[term]), 4))

    print("\nReported for context, NOT compared (the two implementations differ by design):")
    wald = np.exp(f.conf_int())
    print(f"  Wald 95% CI for the STD odds ratio: {wald.loc['std', 0]:.3f}-{wald.loc['std', 1]:.3f}")
    print("    R reports a profile-likelihood interval of 1.175-4.98 for the same coefficient.")
    f2 = smf.logit("bx ~ std + cr(age, df=4) + partners", x).fit(disp=0)
    f3 = smf.logit("bx ~ std + age + cr(partners, df=4)", x).fit(disp=0)
    for nm, ff in [("age", f2), ("partners", f3)]:
        lr = 2 * (ff.llf - f.llf)
        dfd = ff.df_model - f.df_model
        p = stats.chi2.sf(lr, dfd)
        verdict = "no evidence of non-linearity" if p > 0.05 else "NON-LINEARITY SUGGESTED"
        print(f"  linearity LRT {nm}: chi2 {lr:.2f}, df {dfd:.0f}, p {p:.3f} -> {verdict}")
        if p <= 0.05:
            failures.append(f"linearity check for {nm} disagrees with R's conclusion (p={p:.3f})")
    print("    R uses splines::ns(); this script uses patsy cr(), so the statistics differ.")
    print("    R reported age p = 0.682 and partners p = 0.718: the same conclusion.")

    print()
    if failures:
        print(f"{len(failures)} CHECK(S) FAILED:")
        for f_ in failures:
            print("  -", f_)
        return 1
    print(f"All {len(results)} compared values match R/analysis.R within tolerance.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else "data/risk_factors_cervical_cancer.csv"))
