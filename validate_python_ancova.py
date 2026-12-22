# Recomputes the eight tests with statsmodels on the data sets written by validate_ancova.R.
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

data = pd.read_csv("check/datasets.csv")
rp = pd.read_csv("check/r_pvalues.csv").set_index("case")

def pval(formula, d, row, **kw):
    return anova_lm(smf.ols(formula, d).fit(), **kw).loc[row, "PR(>F)"]

worst = 0.0
for case, d in data.groupby("case"):
    d = d.assign(A=d.A.astype("category"), xc=d.x - d.x.mean())
    p = {
        "Oneway": pval("y ~ C(A)", d, "C(A)"),
        "R_default": pval("y ~ C(A) * x", d, "C(A)"),
        "TypeII": pval("y ~ C(A) * x", d, "C(A)", typ=2),
        "ANCOVA": pval("y ~ x + C(A)", d, "C(A)", typ=2),
        "TypeIII_raw": pval("y ~ C(A, Sum) * x", d, "C(A, Sum)", typ=3),
        "TypeIII_ctr": pval("y ~ C(A, Sum) * xc", d, "C(A, Sum)", typ=3),
        "TypeIII_ctr_HC3": pval("y ~ C(A, Sum) * xc", d, "C(A, Sum)", typ=3, robust="hc3"),
    }
    p_int = pval("y ~ C(A) * x", d, "C(A):x", typ=2)
    p["Drop_int"] = p["ANCOVA"] if p_int > 0.05 else p["TypeIII_raw"]
    worst = max(worst, max(abs(v - rp.loc[case, k]) for k, v in p.items()))

print(f"{data.case.nunique()} data sets, largest difference in p: {worst:.2e}")
