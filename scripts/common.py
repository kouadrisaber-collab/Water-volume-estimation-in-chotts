"""Shared paths and constants. Every path resolves relative to this file, so the
scripts run unchanged from a fresh clone, from any working directory."""
from pathlib import Path

ROOT    = Path(__file__).resolve().parent.parent
DATA    = ROOT / "data"
OUTDIR  = ROOT / "outputs"
OUTDIR.mkdir(exist_ok=True)

CHOTTS = ["Djerid", "Gharsa", "Melghigh", "Merouane"]

# analysis rectangles (WGS84: west, south, east, north), as used for every product
RECT = {
    "Djerid":   [7.724641, 33.290255, 9.464564, 34.065671],
    "Gharsa":   [7.360559, 33.915131, 8.235854, 34.258467],
    "Melghigh": [5.825829, 34.089807, 6.996115, 34.913205],
    "Merouane": [5.927028, 33.853596, 6.500225, 34.212210],
}

# index thresholds as applied, on SCALED surface reflectance (see README)
MNDWI_THRESHOLD = -0.10
MNDSI_THRESHOLD =  0.12

# brine lithium concentration assumed per country (mg/L), from the literature
LI_CONC = {"Djerid": 44.1, "Gharsa": 44.1, "Melghigh": 66.0, "Merouane": 66.0}

# runoff coefficient range for arid Maghreb catchments
RUNOFF_MIN, RUNOFF_MAX = 0.02, 0.10

# Landsat-8 Collection-2 Level-2 surface-reflectance scaling
L8_SCALE, L8_OFFSET = 2.75e-5, -0.2


def load_volumes():
    """Monthly DEM-derived volume series for all four chotts, both DEMs."""
    import pandas as pd
    frames = [pd.read_csv(DATA / "volumes" / f"{c}_volumes.csv").assign(chott=c)
              for c in CHOTTS]
    d = pd.concat(frames, ignore_index=True)
    d["Date"] = d["Date"].astype(str)
    return d


def save(df, name, index=False):
    p = OUTDIR / name
    df.to_csv(p, index=index)
    print(f"  wrote {p.relative_to(ROOT)}")
    return p
