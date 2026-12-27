"""Step 5 - accuracy of the water classification against the 120-point sample
(Section 4.1, Table 3).

The deposited table data/validation/validation_120_points.csv holds, for every
point, its basin, stratum, validation month, the label given independently by
each of the two interpreters, the consensus label where they agree, and the
classifier's prediction. Point coordinates are withheld because several fall on
privately held parcels; they are available from the corresponding author.
"""
import math, collections
import pandas as pd
from common import DATA, CHOTTS, save

WATER, NONWATER = "water", "non-water"


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z / (1 + z * z / n) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0.0, centre - half) * 100, min(1.0, centre + half) * 100


def matrix(pairs):
    """pairs: iterable of (predicted, reference)."""
    m = collections.Counter(pairs)
    TP = m[(WATER, WATER)]; FP = m[(WATER, NONWATER)]
    FN = m[(NONWATER, WATER)]; TN = m[(NONWATER, NONWATER)]
    N = TP + FP + FN + TN
    if N == 0:
        return None
    oa = (TP + TN) / N
    pe = ((TP + FP) * (TP + FN) + (FN + TN) * (FP + TN)) / (N * N)
    lo, hi = wilson(TP + TN, N)
    return dict(n=N, TP=TP, FP=FP, FN=FN, TN=TN,
                OA=round(oa * 100, 1), CI_lo=round(lo, 1), CI_hi=round(hi, 1),
                kappa=round((oa - pe) / (1 - pe), 3) if pe < 1 else float("nan"),
                PA_water=round(100 * TP / (TP + FN), 1) if TP + FN else float("nan"),
                UA_water=round(100 * TP / (TP + FP), 1) if TP + FP else float("nan"),
                F1=round(2 * TP / (2 * TP + FP + FN), 3) if (2 * TP + FP + FN) else float("nan"))


def interrater(v):
    both = v[v.interpreter_1_SK.isin([WATER, NONWATER]) &
             v.interpreter_2_ZN.isin([WATER, NONWATER])]
    n = len(both)
    agree = (both.interpreter_1_SK == both.interpreter_2_ZN).sum()
    p1 = (both.interpreter_1_SK == WATER).mean()
    p2 = (both.interpreter_2_ZN == WATER).mean()
    pe = p1 * p2 + (1 - p1) * (1 - p2)
    po = agree / n
    return dict(n=n, agreement_pct=round(100 * po, 1),
                kappa=round((po - pe) / (1 - pe), 3))


def run():
    v = pd.read_csv(DATA / "validation" / "validation_120_points.csv")
    cons = v[v.consensus.isin([WATER, NONWATER])]
    rows = []
    s = matrix(zip(cons.mask_prediction, cons.consensus))
    rows.append(dict(scope="Consensus (both interpreters agree)", **s))
    for lab, col in [("Interpreter 1 (field experience)", "interpreter_1_SK"),
                     ("Interpreter 2", "interpreter_2_ZN")]:
        sub = v[v[col].isin([WATER, NONWATER])]
        rows.append(dict(scope=lab, **matrix(zip(sub.mask_prediction, sub[col]))))
    for c in CHOTTS:
        sub = cons[cons.chott == c]
        rows.append(dict(scope=f"Consensus - Chott {c}", **matrix(zip(sub.mask_prediction, sub.consensus))))
    for st in ["frequent", "seasonal", "rarely water"]:
        sub = cons[cons.stratum.str.split("(").str[0].str.strip() == st]
        if len(sub):
            rows.append(dict(scope=f"Consensus - {st} stratum",
                             **matrix(zip(sub.mask_prediction, sub.consensus))))
    return pd.DataFrame(rows), interrater(v)


if __name__ == "__main__":
    df, ir = run()
    pd.set_option("display.width", 220)
    print(df.to_string(index=False))
    print(f"\nInter-interpreter agreement: {ir['agreement_pct']}% on {ir['n']} "
          f"jointly decided points, Cohen's kappa {ir['kappa']}")
    save(df, "table03_accuracy.csv")
