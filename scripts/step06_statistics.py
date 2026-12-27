"""Step 6 - trends and climate relationships (Sections 4.2.3 and 4.2.4,
Tables 4 and 5), computed from the deposited monthly series.

Three corrections are applied, and they change the conclusions:

  * seasonality   - Mann-Kendall in its seasonal form, period 12
  * autocorrelation - the correlated seasonal Mann-Kendall variance correction
    for trends; an effective sample size n_eff = n(1-r1r2)/(1+r1r2) for
    correlations
  * multiple testing - Benjamini-Hochberg false discovery rate within each basin
"""
import numpy as np
import pandas as pd
from scipy import stats
from common import CHOTTS, DATA, load_volumes, save

LAGS = range(0, 7)


def lag1(x):
    x = np.asarray(x, float)
    x = x - x.mean()
    denom = (x * x).sum()
    return float((x[1:] * x[:-1]).sum() / denom) if denom else 0.0


def trends():
    import pymannkendall as mk
    v = load_volumes()
    v = v[v.dem == "SRTM"].sort_values(["chott", "Date"])
    rows = []
    for c in CHOTTS:
        s = v[v.chott == c].Total_Surface_Area_km2.to_numpy()
        naive = mk.seasonal_test(s, period=12)
        corr  = mk.correlated_seasonal_test(s, period=12)
        rows.append(dict(Chott=c, lag1_autocorrelation=round(lag1(s), 2),
                         p_naive=round(naive.p, 4), p_corrected=round(corr.p, 4),
                         conclusion=("Decreasing" if corr.p < 0.05 and corr.slope < 0
                                     else "Increasing" if corr.p < 0.05 else "No trend"),
                         theil_sen_km2_per_yr=(round(corr.slope * 12, 0)
                                               if corr.p < 0.05 else None)))
    return pd.DataFrame(rows)


def effective_n(x, y):
    r1, r2 = lag1(x), lag1(y)
    n = len(x)
    f = (1 - r1 * r2) / (1 + r1 * r2)
    return max(3.0, min(n, n * f))


def bh(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    m = len(p)
    q = np.empty(m)
    prev = 1.0
    for rank, idx in enumerate(reversed(order), 1):
        i = m - rank + 1
        prev = min(prev, p[idx] * m / i)
        q[idx] = prev
    return q


def correlations():
    v = load_volumes()
    v = v[v.dem == "SRTM"]
    clim = pd.read_csv(DATA / "climate" / "monthly_climate_2019_2024.csv")
    rows = []
    for c in CHOTTS:
        a = (v[v.chott == c][["Date", "Total_Surface_Area_km2"]]
             .rename(columns={"Date": "date"}).sort_values("date"))
        k = clim[clim.chott == c].sort_values("date")
        m = a.merge(k, on="date").reset_index(drop=True)
        area = m.Total_Surface_Area_km2.to_numpy()
        recs = []
        for L in LAGS:
            cum = m.rain_mm.rolling(L + 1, min_periods=L + 1).sum().to_numpy()
            ok = ~np.isnan(cum)
            x, y = cum[ok], area[ok]
            r, p = stats.pearsonr(x, y)
            ne = effective_n(x, y)
            t = r * np.sqrt(max(ne - 2, 1) / max(1 - r * r, 1e-12))
            recs.append(dict(Chott=c, predictor=f"Rainfall, lag {L} mo", r=round(r, 3),
                             n=int(ok.sum()), n_eff=round(ne, 1),
                             p_uncorrected=round(p, 4),
                             p_eff=round(2 * stats.t.sf(abs(t), max(ne - 2, 1)), 4)))
        for col, lab in [("pet_mm", "PET"), ("rh_pct", "Relative humidity")]:
            x = m[col].to_numpy()
            r, p = stats.pearsonr(x, area)
            ne = effective_n(x, area)
            t = r * np.sqrt(max(ne - 2, 1) / max(1 - r * r, 1e-12))
            recs.append(dict(Chott=c, predictor=lab, r=round(r, 3), n=len(x),
                             n_eff=round(ne, 1), p_uncorrected=round(p, 4),
                             p_eff=round(2 * stats.t.sf(abs(t), max(ne - 2, 1)), 4)))
        q = bh([x["p_eff"] for x in recs])
        for rec, qq in zip(recs, q):
            rec["q_FDR"] = round(float(qq), 3)
            rec["survives"] = "Yes" if qq < 0.05 else "No"
        rows += recs
    return pd.DataFrame(rows)


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    t = trends(); print("TRENDS (Table 4)\n", t.to_string(index=False))
    save(t, "table04_trends.csv")
    c = correlations()
    best = (c[c.predictor.str.startswith("Rainfall")]
            .loc[lambda d: d.groupby("Chott").r.apply(lambda s: s.abs().idxmax()).values])
    rest = c[~c.predictor.str.startswith("Rainfall")]
    tab5 = pd.concat([best, rest]).sort_values(["Chott", "predictor"])
    print("\nCLIMATE RELATIONSHIPS (Table 5)\n", tab5.to_string(index=False))
    save(tab5, "table05_climate.csv")
    save(c, "climate_all_36_tests.csv")
    print(f"\n{(c.q_FDR < 0.05).sum()} of {len(c)} tests survive the FDR correction")
