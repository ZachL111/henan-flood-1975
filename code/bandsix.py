"""After the verdict: the two other pictures with a larger share of 'water' in the place of the sheet, seen in band 6, the second infrared band of the same camera, in which water is dark as well."""
import glob
import json
import os
import urllib.request

import numpy as np
from scipy import ndimage as ndi

import landsat as L
from fetch_landsat import API, OUT, get
from lineup import line_up
from scams import ROOT

SCENES = {"1975-08-22": "LM02_L1GS_133036_19750822", "1976-06-23": "LM02_L1TP_133036_19760623", "1981-11-15": "LM03_L1GS_133036_19811115"}


def main():
    token = json.loads(get(API + "sas/v1/token/landsat-c2-l1"))["token"]
    sheet = np.load(ROOT / "data/external/sheet_maps.npz")["sheet"]
    ref = [L.band("LM02_L1TP_133036_19750909", b) for b in (5, 7)]
    out = {}
    for d, s in SCENES.items():
        if not glob.glob(str(OUT / f"{s}*_B6.TIF")):
            f = json.loads(get(API + "stac/v1/collections/landsat-c2-l1/items/" + s + "_02_T2"))
            u = f["assets"]["nir08"]["href"]
            (OUT / os.path.basename(u)).write_bytes(get(u + "?" + token))
        (b5, b7, b6), note = line_up(ref, [L.band(s, 5), L.band(s, 7)], [L.band(s, 6)])
        clear = np.isfinite(b5) & np.isfinite(b6) & np.isfinite(b7) & (ndi.distance_transform_edt(~ndi.binary_opening(np.nan_to_num(b5) > 0.25)) * L.PX > 1500)
        m = sheet & clear
        out[d] = dict(points=int(m.sum()), band_5=round(float(np.median(b5[m])), 3), band_6=round(float(np.median(b6[m])), 3), band_7=round(float(np.median(b7[m])), 3),
                      band_7_at_its_lowest_value=round(float((b7[m] <= np.nanmin(b7) + 1e-4).mean()), 2), wet_by_band_7=round(float(((b7 < 0.10) & (b7 < b5))[m].mean()), 3), wet_by_band_6_and_7=round(float(((b7 < 0.10) & (b7 < b5) & (b6 < b5))[m].mean()), 3))
        print(d, out[d], flush=True)
    (ROOT / "results/after_band_six.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
