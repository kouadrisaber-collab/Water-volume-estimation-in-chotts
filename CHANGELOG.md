# Changelog

## Round 4 revision

Replaces the round-3 code and derived data. The earlier pipeline applied the
spectral indices to unscaled Landsat Collection-2 digital numbers and does not
reproduce the tables in the current article.

### Single sensor

All four basins are now analysed with Landsat-8 alone, for every month of
2019–2024. The previous version used Sentinel-2 at Chott Djerid and Landsat-8
elsewhere, which left every between-basin comparison confounded with a change of
sensor. The cost is a coarser pixel at Chott Djerid, accepted in exchange for
comparability.

### Radiometric scaling corrected

Collection-2 Level-2 digital numbers are converted with `SR = DN × 2.75e-5 − 0.2`.
The multiplicative factor cancels in a normalised difference; **the additive offset
does not**. Omitting it biased every index value. One consequence: correcting the
scaling displaces MNDWI by about −0.12, so the threshold `-0.10` is not on the same
scale as the `-0.10` chosen in the previous version.

### Accuracy assessment rebuilt

The previous 100 % accuracy rested on 20 field points that were also used to select
the threshold. Replaced by a stratified probability sample of 120 points, interpreted
independently by two analysts, one with field experience in these basins.

| | |
|---|---|
| Inter-interpreter agreement | 82.6 % (κ 0.614), falling to 60.0 % at the seasonal margin |
| Overall accuracy, consensus reference | 78.9 % (κ 0.553) |
| Producer's accuracy, water | 88.5 % |
| **User's accuracy, water** | **59.0 %** |

Roughly four in ten pixels mapped as water are not water, so mapped areas are
reported throughout as **upper bounds**.

### DEM-derived depth tested and rejected

Four independent diagnostics (`scripts/step03_dem_diagnostics.py`):

1. **Noise floor.** Over the playa floors, where the true surface is essentially
   horizontal, pixel-to-pixel roughness is 2.9–5.0 m in SRTM and 1.2–2.0 m in
   Copernicus GLO-30 — against an inundation depth of order 0.1–1 m.
2. **Null test.** Replacing the DEM with a flat surface carrying that noise, and
   keeping the real water masks, reproduces 74–131 % of the volume obtained from the
   real DEM. The terrain contributes nothing the noise does not.
3. **Sign test.** The routine keeps only the positive part of the elevation residual;
   discarding half of a symmetric error must yield a positive mean. Keeping the sign
   gives depths that scatter about zero, negative in half the cases, and converging
   towards zero on the more accurate DEM.
4. **Water balance.** The DEM depths exceed the water physically available to the
   catchments by up to 33×.

The null test needs nothing but numpy and runs in seconds. If you estimate volumes by
DEM differencing in low-relief terrain, it is worth running on your own data.

### Depth from a catchment water balance

Depth is now bounded by catchment inflow — HydroSHEDS catchments, CHIRPS rainfall,
runoff coefficient 2–10 % — giving 0.06–1.87 m across the four basins. These are upper
bounds: they credit each basin with a full year of runoff standing on its surface at
once. Cross-checked against evaporative lifetime.

### Statistics corrected

Seasonal Mann-Kendall with the correlated-seasonal variance correction for
autocorrelation (lag-1 0.47–0.88); effective sample size for correlations;
Benjamini-Hochberg FDR within each basin. A significant decline survives at Chott
Melghigh and Chott Merouane only; the increase previously reported at Chott Djerid
does not survive and is withdrawn. Of 36 climate tests, 12 survive correction.

### Consequence for the results

Volumes are one to two orders of magnitude smaller than previously reported, and the
ranking changes: **Chott Melghigh, not Chott Djerid**, carries the largest hypothetical
lithium potential, in 85.5 % of Monte Carlo draws. Chott Djerid floods most widely but
is fed by the driest catchment, so its water is spread thinnest. The other three basins
cannot be distinguished and are not ranked.

### Retained from the previous version

`LICENSE`, `CITATION.cff`, the study-area extents (with the sensor and threshold columns
corrected), the 20 field points as the record of threshold selection **only**, and the
climate extraction with land-surface temperature and actual evapotranspiration that
underlies Figure 9.

The repository state at the round-3 submission is commit `82a31e5`.
