"""Step 7 - Monte Carlo uncertainty and ranking stability (Section 4.4, Table 9).

The hypothetical lithium potential is a product of three uncertain quantities,
none of them Gaussian, so the uncertainty is propagated by sampling rather than
by first-order error propagation:

  mapped area   uniform over 0.59-1.00 of the measured value. The lower limit is
                the measured user's accuracy for the water class (Section 4.1),
                so classification error enters through a quantity we measured.
  runoff coeff. log-uniform over 0.02-0.10, propagating linearly into depth.
  brine conc.   uniform within +/- 50 per cent of the literature value.
"""
import numpy as np
import pandas as pd
from common import CHOTTS, LI_CONC, RUNOFF_MIN, RUNOFF_MAX, save
from step04_water_balance import water_balance

N_DRAWS = 200_000
AREA_LO = 0.59          # user's accuracy for water, Section 4.1


def simulate(n=N_DRAWS, seed=1):
    rng = np.random.default_rng(seed)
    wb = water_balance().set_index("Chott")
    draws = {}
    for c in CHOTTS:
        r = wb.loc[c]
        coeff = np.exp(rng.uniform(np.log(RUNOFF_MIN), np.log(RUNOFF_MAX), n))
        depth = r.depth_lo_m * (coeff / RUNOFF_MIN)
        area  = r.mapped_area_km2 * 1e6 * rng.uniform(AREA_LO, 1.0, n)
        conc  = LI_CONC[c] * rng.uniform(0.5, 1.5, n)
        draws[c] = area * depth * conc * 1e-6          # tonnes
    return draws


def summarise(draws):
    M = np.vstack([draws[c] for c in CHOTTS])
    order = np.argsort(-M, axis=0)
    rows = []
    for i, c in enumerate(CHOTTS):
        rows.append(dict(Chott=c,
                         median_Li_t=round(float(np.median(M[i]))),
                         p05_Li_t=round(float(np.percentile(M[i], 5))),
                         p95_Li_t=round(float(np.percentile(M[i], 95))),
                         P_largest_pct=round(100 * float(np.mean(order[0] == i)), 1)))
    df = pd.DataFrame(rows)
    pair = pd.DataFrame(
        [[("-" if i == j else round(100 * float(np.mean(M[i] > M[j])))) for j in range(4)]
         for i in range(4)], index=CHOTTS, columns=CHOTTS)
    full = float(np.mean(np.all(order == np.argsort(-np.median(M, axis=1))[:, None], axis=0)))
    return df, pair, full


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    draws = simulate()
    df, pair, full = summarise(draws)
    print("MONTE CARLO DISTRIBUTION (Table 9)\n", df.to_string(index=False))
    print("\nP(row basin exceeds column basin), per cent\n", pair.to_string())
    print(f"\nP(the full four-basin ordering is preserved) = {100*full:.1f} per cent")
    save(df, "table09_monte_carlo.csv")
