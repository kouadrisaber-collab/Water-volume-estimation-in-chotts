"""Step 4 - inundation depth bounded by the catchment water balance (Section 3.3).

Water standing on a chott must have reached it, so the mean depth over the
flooded area is bounded by the volume delivered to the basin:

    depth = (catchment rainfall x catchment area x runoff coefficient) / water area

Catchments are HydroSHEDS level-6; rainfall is CHIRPS averaged over 2019-2024;
both are deposited in data/catchments.json. The runoff coefficient is bracketed
at 2-10 per cent, the range reported for arid Maghreb catchments.

The depths this returns are UPPER BOUNDS: they credit each basin with a full
year of runoff standing on its surface at once, with no loss to evaporation or
infiltration.
"""
import json
import pandas as pd
from common import (CHOTTS, DATA, LI_CONC, RUNOFF_MIN, RUNOFF_MAX,
                    load_volumes, save)

PET_MM_PER_YEAR = 2000.0        # regional potential evapotranspiration


def water_balance():
    catch = json.load(open(DATA / "catchments.json"))
    vols  = load_volumes()
    vols  = vols[vols.dem == "SRTM"]
    rows = []
    for c in CHOTTS:
        area_m2   = vols[vols.chott == c].Total_Surface_Area_km2.mean() * 1e6
        catch_m2  = catch[c]["area_km2"] * 1e6
        rain_m    = catch[c]["rain_mm_yr"] / 1000.0
        d_lo = rain_m * catch_m2 * RUNOFF_MIN / area_m2
        d_hi = rain_m * catch_m2 * RUNOFF_MAX / area_m2
        v_lo, v_hi = area_m2 * d_lo, area_m2 * d_hi
        conc = LI_CONC[c]
        mid_depth = (d_lo + d_hi) / 2        # midpoint of the runoff range, as in the paper
        rows.append(dict(
            Chott=c,
            catchment_km2=catch[c]["area_km2"],
            rainfall_mm_yr=round(catch[c]["rain_mm_yr"], 1),
            mapped_area_km2=round(area_m2 / 1e6, 1),
            depth_lo_m=round(d_lo, 4), depth_hi_m=round(d_hi, 4),
            volume_lo_Mm3=round(v_lo / 1e6, 1), volume_hi_Mm3=round(v_hi / 1e6, 1),
            Li_conc_mgL=conc,
            Li_lo_t=round(v_lo * conc * 1e-6 * 0.5),
            Li_hi_t=round(v_hi * conc * 1e-6 * 1.5),
            evaporative_lifetime_days=round(mid_depth * 1000 / (PET_MM_PER_YEAR / 365)),
        ))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = water_balance()
    pd.set_option("display.width", 200)
    print(df.to_string(index=False))
    save(df, "table07_water_balance.csv")
