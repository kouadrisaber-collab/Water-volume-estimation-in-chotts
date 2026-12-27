"""Step 2 - the DEM-differencing volume routine, as used in the previous version.

This routine is SUPERSEDED. It is retained so that the earlier estimates can be
reproduced and compared; step03_dem_diagnostics.py shows why its depths are not
interpretable as water depth. Depth in the current version comes from
step04_water_balance.py instead.

Method: connected water bodies are labelled with four-connectivity; components
smaller than MIN_PIXELS are discarded as speckle; each component is given a
horizontal water surface at the MEAN elevation of its own boundary pixels; depth
is the difference between that surface and the DEM, restricted to positive
values; volume is depth integrated over area.
"""
import numpy as np
from scipy.ndimage import label, binary_erosion, find_objects

MIN_PIXELS = 10
PIT_CAP    = 10.0        # metres, for the capped-volume diagnostic column


def volume(mask, dem, nodata, pixel_area_m2):
    lab, n = label(mask)
    empty = dict(Total_Surface_Area_km2=0.0, Avg_Depth_m=0.0, Max_Depth_m=0.0,
                 Surface_Elevation_m=np.nan, Water_Bodies_Count=0,
                 Water_Volume_m3=0.0, Water_Volume_m3_capped10m=0.0)
    if n == 0:
        return empty
    sizes  = np.bincount(lab.ravel())
    slices = find_objects(lab)
    vol = capped = area = depth_sum = 0.0
    px = bodies = 0
    mx = 0.0
    elevations = []
    for i, sl in enumerate(slices, 1):
        if sl is None or sizes[i] < MIN_PIXELS:
            continue
        sub  = (lab[sl] == i)
        sdem = dem[sl]
        boundary = sub ^ binary_erosion(sub)
        ok = sdem != nodata
        edge = sdem[boundary & ok]
        if edge.size == 0:
            continue
        surface = float(edge.mean())
        elevations.append(surface)
        valid = sub & ok
        d = surface - sdem
        d = np.where(valid & (d > 0), d, 0.0)       # positive residuals only
        vol    += float(d.sum()) * pixel_area_m2
        capped += float(np.minimum(d, PIT_CAP).sum()) * pixel_area_m2
        area   += int(valid.sum()) * pixel_area_m2
        dd = d[d > 0]
        if dd.size:
            depth_sum += float(dd.sum()); px += int(dd.size)
            mx = max(mx, float(dd.max()))
        bodies += 1
    return dict(
        Total_Surface_Area_km2=round(area / 1e6, 4),
        Avg_Depth_m=round(depth_sum / px, 3) if px else 0.0,
        Max_Depth_m=round(mx, 3),
        Surface_Elevation_m=round(float(np.mean(elevations)), 2) if elevations else np.nan,
        Water_Bodies_Count=bodies,
        Water_Volume_m3=round(vol, 2),
        Water_Volume_m3_capped10m=round(capped, 2),
    )
