"""Test 3c: the sheet of water in the Landsat 2 picture of 22 August 1975 against the same place on seven other dates."""
import concurrent.futures as cf
import json

import numpy as np
import rasterio
from scipy import ndimage as ndi

import landsat as L
from lineup import line_up
from scams import ROOT, km

SCENES = {"1975-06-29": "LM02_L1TP_133036_19750629", "1975-08-22": "LM02_L1GS_133036_19750822", "1975-05-06": "LM02_L1TP_133036_19750506", "1975-09-09": "LM02_L1TP_133036_19750909",
          "1975-10-15": "LM02_L1TP_133036_19751015", "1976-07-29": "LM02_L1TP_133036_19760729", "1979-08-10": "LM03_L1TP_133036_19790810", "1979-09-06": "LM02_L1TP_133036_19790906"}
LATER = ("1976-07-29", "1979-08-10", "1979-09-06")
REF = "1975-09-09"                                       # exactly placed by the USGS, same season as 22 August
K = L.PX ** 2 / 1e6


def places():
    yy, xx = np.mgrid[0:L.SHAPE[0] + 20:20, 0:L.SHAPE[1] + 20:20]
    lo, la = rasterio.warp.transform("EPSG:32649", "EPSG:4326", (L.E0 + (xx + .5) * L.PX).ravel(), (L.N1 - (yy + .5) * L.PX).ravel())
    r, c = np.mgrid[0:L.SHAPE[0], 0:L.SHAPE[1]]
    return tuple(ndi.map_coordinates(np.array(v).reshape(yy.shape), [r / 20, c / 20], order=1) for v in (la, lo))


def prepare(d):
    b4, b5, b7 = (L.band(SCENES[d], b) for b in (4, 5, 7))
    if d == REF:
        return (b4, b5, b7), "reference"
    got, note = line_up([L.band(SCENES[REF], b) for b in (5, 7)], [b5, b7], [b4])
    return (None if got is None else (got[2], got[0], got[1])), note


def main():
    lat, lon = places()
    area = (lat >= 33.4) & (lat <= 34.2) & (lon >= 113.0) & (lon <= 116.6)
    with cf.ProcessPoolExecutor(4) as ex:
        got = dict(zip(SCENES, ex.map(prepare, SCENES)))
    pic, info = {}, {}
    for d, (bands, info[d]) in got.items():
        if bands is None:
            raise SystemExit(f"{d} could not be lined up: {info[d]}")
        b4, b5, b7 = bands
        see = area & np.isfinite(b5) & np.isfinite(b7)
        cloud = ndi.binary_opening(see & (b5 > 0.25))
        clear = see & ((ndi.distance_transform_edt(~cloud) * L.PX > 1500) if cloud.any() else True)
        pic[d] = (b4, b5, b7, clear, clear & (b7 < 0.10) & (b7 < b5))
        print(d, info[d], "clear", round(float(clear.sum() * K)), "water", round(float(pic[d][4].sum() * K), 1), flush=True)
    b, a = pic["1975-06-29"], pic["1975-08-22"]
    both = b[3] & a[3]
    near = lambda w: ndi.distance_transform_edt(~w) * L.PX <= 300
    new, lost = a[4] & both & ~near(b[4]), b[4] & both & ~near(a[4])
    body, n = ndi.label(ndi.binary_closing(a[4], iterations=2) & (km(lat, lon, 33.8, 114.3) <= 40))
    size = np.bincount(body.ravel()) * K
    size[0] = 0
    sheet = (size >= 1.0)[body] & a[4]
    out = dict(new_km2=round(float(new.sum() * K), 1), lost_km2=round(float(lost.sum() * K), 1), compared_km2=round(float(both.sum() * K)),
               sheet_km2=round(float(sheet.sum() * K), 1), largest_body_km2=round(float(size.max()), 1), lining_up=info, water_in_the_sheet={})
    for d in SCENES:
        s = sheet & pic[d][3]
        out["water_in_the_sheet"][d] = dict(seen=round(float(s.sum() / sheet.sum()), 2), share=round(float((s & pic[d][4]).sum() / max(s.sum(), 1)), 3))
    sh = [out["water_in_the_sheet"][d]["share"] for d in LATER]
    out["centre"] = [round(float(lat[sheet].mean()), 3), round(float(lon[sheet].mean()), 3)] if sheet.any() else None
    out["result"] = "FAIL" if max(sh) > 0.5 else "PASS" if new.sum() * K >= 100 and new.sum() >= 3 * lost.sum() and max(sh) < 0.2 else "UNCLEAR"
    (ROOT / "results/test3c.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(ROOT / "data/external/sheet_maps.npz", lat=lat.astype("f4"), lon=lon.astype("f4"), new=new, sheet=sheet, both=both,
                        **{f"{k}_{d}": np.clip(np.nan_to_num(pic[d][i]) * 500, 0, 255).astype("u1") for d in SCENES for i, k in enumerate(("b4", "b5", "b7"))}, **{f"clear_{d}": pic[d][3] for d in SCENES})
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
