"""Step 1 - monthly Landsat-8 composites and the MNDWI / MNDSI masks.

Requires Earth Engine (see ee_auth.py). This is the only step that touches the
image archive; its output is the monthly series deposited under data/volumes/,
so every later step runs offline.

Two points of method are implemented here and are worth reading:

  * Collection-2 Level-2 digital numbers are converted to surface reflectance
    with SR = DN * 2.75e-5 - 0.2. The additive offset does NOT cancel in a
    normalised difference, so applying an index to unscaled digital numbers
    biases every value. An earlier version of this work did exactly that.
  * All four basins use Landsat-8 only, so no comparison between them is
    confounded with a change of sensor.
"""
from common import RECT, MNDWI_THRESHOLD, MNDSI_THRESHOLD, L8_SCALE, L8_OFFSET
import ee_auth

BANDS = ["SR_B3", "SR_B6", "SR_B7"]          # green, SWIR1, SWIR2


def monthly_composite(ee, region, year, month):
    """Cloud-screened monthly median of scaled surface reflectance."""
    d0 = ee.Date.fromYMD(year, month, 1)
    coll = (ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
            .filterBounds(region)
            .filterDate(d0, d0.advance(1, "month")))

    def prep(img):
        qa = img.select("QA_PIXEL")
        clear = (qa.bitwiseAnd(1 << 5).eq(0)          # cloud
                 .And(qa.bitwiseAnd(1 << 3).eq(0))    # cloud shadow
                 .And(qa.bitwiseAnd(1 << 1).eq(0))    # dilated cloud
                 .And(qa.bitwiseAnd(1 << 4).eq(0)))   # cirrus
        return (img.select(BANDS)
                .multiply(L8_SCALE).add(L8_OFFSET)
                .updateMask(clear))

    return coll.map(prep).median(), coll.size()


def masks(ee, region, year, month):
    """Binary open-water and spectrally salt-affected masks for one month."""
    med, n_scenes = monthly_composite(ee, region, year, month)
    water = med.normalizedDifference(["SR_B3", "SR_B6"]).gt(MNDWI_THRESHOLD)
    salt  = med.normalizedDifference(["SR_B6", "SR_B7"]).gt(MNDSI_THRESHOLD)
    return water.unmask(0).toByte(), salt.unmask(0).toByte(), n_scenes


def main():
    ee = ee_auth.init()
    for chott, rect in RECT.items():
        region = ee.Geometry.Rectangle(rect)
        _, _, n = masks(ee, region, 2024, 2)
        print(f"  {chott:9s} February 2024 composite from {n.getInfo()} scenes")
    print("\nTo rebuild the full series, loop years 2019-2024 and months 1-12, "
          "reduce each mask over its rectangle, and pass the mask and DEM to "
          "step02_volume_dem.volume(). The deposited CSVs under data/volumes/ "
          "are that output.")


if __name__ == "__main__":
    main()
