"""Step 3 - the four diagnostics that reject DEM-derived depth (Section 4.3).

Two of the four need the DEM and the masks, so they need Earth Engine; their
results are deposited in data/dem/diagnostics_summary.csv so that
make_all_tables.py reproduces Table 6 offline. The null test below needs
nothing but numpy and can be run by anyone, immediately.
"""
import numpy as np
from scipy.ndimage import label, binary_erosion
from step02_volume_dem import volume


def null_test(shape=(700, 700), pixel_area_m2=900, seed=7):
    """Diagnostic (ii). A perfectly FLAT, DRY surface carrying DEM-like noise.

    True depth is zero everywhere by construction, so whatever the published
    routine returns is artefact. Reported in Section 4.3.
    """
    rng = np.random.default_rng(seed)
    mask = np.ones(shape, bool)
    rows = []
    for sd, label_ in [(0.0, "noise-free"), (1.25, "GLO-30-like"),
                       (2.00, "GLO-30 worst"), (3.00, "SRTM-like"),
                       (5.00, "SRTM at Djerid")]:
        dem = (rng.normal(0.0, sd, shape).astype(np.float32) if sd > 0
               else np.zeros(shape, np.float32))
        r = volume(mask, dem, -32768.0, pixel_area_m2)
        rows.append(dict(noise_sd_m=sd, case=label_,
                         reported_mean_depth_m=r["Avg_Depth_m"],
                         reported_max_depth_m=r["Max_Depth_m"],
                         reported_volume_Mm3=round(r["Water_Volume_m3"] / 1e6, 1)))
    return rows


def signed_vs_clipped(mask, dem, nodata, min_px=10):
    """Diagnostic (iii). The published routine keeps only the POSITIVE part of
    (boundary surface - DEM). Discarding half of a symmetric error necessarily
    yields a positive mean. Keeping the sign gives an unbiased estimate of how
    far a water body's interior really lies below its own boundary."""
    lab, n = label(mask & (dem != nodata) & np.isfinite(dem))
    if n == 0:
        return None
    sizes = np.bincount(lab.ravel())
    from scipy.ndimage import find_objects
    signed = clipped = 0.0
    npx = 0
    for i, sl in enumerate(find_objects(lab), 1):
        if sl is None or sizes[i] < min_px:
            continue
        sub = (lab[sl] == i)
        sdem = dem[sl]
        edge = sdem[sub ^ binary_erosion(sub)]
        edge = edge[np.isfinite(edge)]
        if edge.size == 0:
            continue
        resid = (float(np.median(edge)) - sdem)[sub]
        resid = resid[np.isfinite(resid)]
        signed  += resid.sum()
        clipped += np.clip(resid, 0, None).sum()
        npx     += resid.size
    return signed / npx, clipped / npx, npx


if __name__ == "__main__":
    print("Diagnostic (ii) - null test on a flat, dry surface with DEM-like noise")
    print("True depth is zero in every row below.\n")
    print(f"{'noise sd':>10s}  {'case':16s}{'mean depth':>12s}{'max depth':>11s}{'volume':>12s}")
    for r in null_test():
        print(f"{r['noise_sd_m']:9.2f} m  {r['case']:16s}"
              f"{r['reported_mean_depth_m']:10.3f} m{r['reported_max_depth_m']:9.2f} m"
              f"{r['reported_volume_Mm3']:10.1f} Mm3")
    print("\nFor comparison, the depths the same routine returns on the real DEMs:")
    print("  SRTM 1.24-2.33 m      Copernicus GLO-30 0.46-0.63 m")
    print("\nDiagnostics (i), (iii) and (iv): see data/dem/diagnostics_summary.csv, "
          "step04_water_balance.py and Section 4.3.")
