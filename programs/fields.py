"""After the verdict: where the fields were bare on 9 September 1975, against early September of 1979, and how this fits the sheet of water of 22 August."""
import json

import numpy as np
from scipy import ndimage as ndi

import landsat as L
from scams import ROOT

K = L.PX ** 2 / 1e6


def green(z, d):
    a, b = (np.where(z[f"clear_{d}"], z[f"{k}_{d}"] / 500.0, np.nan) for k in ("b7", "b5"))
    v = (a - b) / (a + b + 1e-6)
    ok = np.isfinite(v)
    w = ndi.uniform_filter(ok.astype(float), 9)
    return np.where(ok & (w > 0.6), ndi.uniform_filter(np.where(ok, v, 0), 9) / np.maximum(w, 1e-6), np.nan)


def main():
    z = np.load(ROOT / "data/external/sheet_maps.npz")
    sheet = z["sheet"]
    g = {d: green(z, d) for d in ("1975-09-09", "1979-09-06", "1979-08-10", "1976-07-29", "1975-06-29")}
    fall = g["1975-09-09"] - g["1979-09-06"]
    seen = np.isfinite(fall)
    fall = fall - np.nanmedian(fall)
    near = ndi.distance_transform_edt(~sheet) * L.PX
    ring = (near > 10000) & (near < 40000) & seen
    out = dict(sheet_seen=round(float((sheet & seen).sum() / sheet.sum()), 2), median_change_in_sheet=round(float(np.median(fall[sheet & seen])), 3),
               median_change_10_to_40_km_away=round(float(np.median(fall[ring])), 3), spread_there=round(float(1.48 * np.median(np.abs(fall[ring] - np.median(fall[ring])))), 3), area_by_limit_km2={})
    for lim in (-0.10, -0.15, -0.20):
        low = seen & (fall < lim)
        lab, n = ndi.label(low)
        ids = np.unique(lab[sheet & low])
        body = np.isin(lab, ids[ids > 0])
        out["area_by_limit_km2"][str(lim)] = dict(joined_to_the_sheet=round(float(body.sum() * K), 1), share_of_sheet=round(float((low & sheet).sum() / (seen & sheet).sum()), 2),
                                                 share_of_the_land_10_to_40_km_away=round(float((low & ring).sum() / ring.sum()), 3))
    (ROOT / "results/after_fields.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
