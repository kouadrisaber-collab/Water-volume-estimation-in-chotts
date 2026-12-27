"""Regenerate every table in the paper from the deposited data.

    python scripts/make_all_tables.py

Runs offline. Earth Engine is needed only to rebuild the monthly series from the
image archive (step01) and the DEM-based diagnostics over the full rasters
(step03); the outputs of both are deposited here.
"""
import pandas as pd
from common import CHOTTS, DATA, LI_CONC, load_volumes, save, OUTDIR
import step05_accuracy, step06_statistics, step07_monte_carlo
from step04_water_balance import water_balance

pd.set_option("display.width", 220)


def table06_dem_assessment():
    dem = pd.read_csv(DATA / "dem" / "dem_comparison.csv")
    diag = pd.read_csv(DATA / "dem" / "diagnostics_summary.csv")
    wb = water_balance().set_index("Chott")
    rows = []
    for _, r in dem.iterrows():
        c = r.Chott
        w = wb.loc[c]
        rows.append(dict(
            Chott=c,
            SRTM_floor_roughness_m=float(diag[diag.chott == c].floor_roughness_SRTM_m.iloc[0]),
            mean_depth_SRTM_m=round(r.depth_SRTM, 2),
            mean_depth_GLO30_m=round(r.depth_GLO30, 2),
            volume_SRTM_Mm3=round(r.vol_SRTM_Mm3),
            volume_GLO30_Mm3=round(r.vol_GLO30_Mm3),
            water_balance_bound_m=f"{w.depth_lo_m:.2f}-{w.depth_hi_m:.2f}",
            DEM_exceeds_bound_by=f"{r.depth_SRTM/w.depth_hi_m:.0f}-{r.depth_SRTM/w.depth_lo_m:.0f}x"))
    return pd.DataFrame(rows)


def table08_concentration_sensitivity():
    wb = water_balance()
    rows = []
    for _, r in wb.iterrows():
        vmid = (r.volume_lo_Mm3 * r.volume_hi_Mm3) ** 0.5 * 1e6
        row = dict(Chott=r.Chott, water_volume_Mm3=round(vmid / 1e6))
        for mult in (0.5, 1.0, 1.5, 2.0):
            row[f"Li_t_at_{mult:g}x_literature"] = round(vmid * r.Li_conc_mgL * mult * 1e-6)
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    print("=" * 78); print("Table 3 - accuracy of the water classification"); print("=" * 78)
    acc, ir = step05_accuracy.run()
    print(acc.to_string(index=False))
    print(f"inter-interpreter agreement {ir['agreement_pct']}% (kappa {ir['kappa']}) on n={ir['n']}")
    save(acc, "table03_accuracy.csv")

    print("\n" + "=" * 78); print("Table 4 - trends in monthly water area"); print("=" * 78)
    t4 = step06_statistics.trends(); print(t4.to_string(index=False)); save(t4, "table04_trends.csv")

    print("\n" + "=" * 78); print("Table 5 - relationships with climate"); print("=" * 78)
    allc = step06_statistics.correlations()
    best = allc[allc.predictor.str.startswith("Rainfall")].loc[
        lambda d: d.groupby("Chott").r.apply(lambda s: s.abs().idxmax()).values]
    t5 = pd.concat([best, allc[~allc.predictor.str.startswith("Rainfall")]]).sort_values(["Chott", "predictor"])
    print(t5.to_string(index=False)); save(t5, "table05_climate.csv")
    save(allc, "climate_all_36_tests.csv")

    print("\n" + "=" * 78); print("Table 6 - assessment of DEM-derived depth"); print("=" * 78)
    t6 = table06_dem_assessment(); print(t6.to_string(index=False)); save(t6, "table06_dem_assessment.csv")

    print("\n" + "=" * 78); print("Table 7 - water balance, volume and lithium potential"); print("=" * 78)
    t7 = water_balance(); print(t7.to_string(index=False)); save(t7, "table07_water_balance.csv")

    print("\n" + "=" * 78); print("Table 8 - sensitivity to assumed concentration"); print("=" * 78)
    t8 = table08_concentration_sensitivity(); print(t8.to_string(index=False)); save(t8, "table08_concentration.csv")

    print("\n" + "=" * 78); print("Table 9 - Monte Carlo distribution and ranking"); print("=" * 78)
    draws = step07_monte_carlo.simulate()
    t9, pair, full = step07_monte_carlo.summarise(draws)
    print(t9.to_string(index=False))
    print(f"\nP(full ordering preserved) = {100*full:.1f} per cent")
    save(t9, "table09_monte_carlo.csv")

    print(f"\nAll tables written to {OUTDIR}")


if __name__ == "__main__":
    main()
