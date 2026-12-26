"""Test 3: new open water in the Landsat 2 pictures of 21 and 22 August 1975, against 16 July and 4 August."""
import glob
import json
import re

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject, transform
from scipy import ndimage as ndi

from lineup import line_up
from scams import ROOT

SRC = ROOT / "data/external/landsat"
PAIRS = {"132": ("LM02_L1TP_132036_19750716", "LM02_L1TP_132036_19750821"), "133": ("LM02_L1GS_133036_19750804", "LM02_L1GS_133036_19750822")}
PX = 60.0
E0, N0, E1, N1 = 685000, 3690000, 1030000, 3792000           # UTM zone 49, holds 33.4 to 34.2 N, 113.0 to 116.6 E
SHAPE = (int((N1 - N0) / PX), int((E1 - E0) / PX))
TO = rasterio.transform.from_origin(E0, N1, PX, PX)


def band(scene, b):
    name = glob.glob(str(SRC / f"{scene}*_B{b}.TIF"))[0]
    mtl = open(glob.glob(str(SRC / f"{scene}*_MTL.txt"))[0]).read()
    g = lambda k: float(re.search(rf"\b{k}_BAND_{b} = (\S+)", mtl).group(1))
    sun = np.sin(np.radians(float(re.search(r"SUN_ELEVATION = (\S+)", mtl).group(1))))
    with rasterio.open(name) as f:
        dn = f.read(1).astype("f4")
        dn[dn == 0] = np.nan
        out = np.full(SHAPE, np.nan, "f4")
        reproject((dn * g("REFLECTANCE_MULT") + g("REFLECTANCE_ADD")) / sun, out, src_transform=f.transform, src_crs=f.crs, dst_transform=TO, dst_crs="EPSG:32649",
                  src_nodata=np.nan, dst_nodata=np.nan, resampling=Resampling.nearest)
    return out


def main():
    yy, xx = np.mgrid[0:SHAPE[0]:20, 0:SHAPE[1]:20]
    lo, la = transform("EPSG:32649", "EPSG:4326", (E0 + (xx + 10) * PX).ravel(), (N1 - (yy + 10) * PX).ravel())
    up = lambda v: ndi.zoom(np.array(v).reshape(yy.shape), 20, order=1)[:SHAPE[0], :SHAPE[1]]
    lat, lon = up(la), up(lo)
    area = np.zeros(SHAPE, bool)
    area[:lat.shape[0], :lat.shape[1]] = (lat >= 33.4) & (lat <= 34.2) & (lon >= 113.0) & (lon <= 116.6)
    out, keep = {}, {}
    for path, (before, after) in PAIRS.items():
        p = {}
        for w, scene in (("before", before), ("after", after)):
            b5, b7 = band(scene, 5), band(scene, 7)
            p[w] = [b5, b7]
        # both pictures of path 133 are only roughly placed, so they are lined up with the exactly placed picture of 9 September; no water is counted in that one
        ref = p["before"] if path == "132" else [band("LM02_L1TP_133036_19750909", b) for b in (5, 7)]
        notes = {}
        for w in ("before", "after"):
            if p[w] is ref:
                continue
            got, notes[w] = line_up(ref, p[w])
            p[w] = got
        if any(v is None for v in p.values()):
            out[path] = dict(before=before[-8:], after=after[-8:], lining_up=notes, note="could not be lined up, nothing compared", new_km2=0.0, lost_km2=0.0)
            print(path, json.dumps(out[path]), flush=True)
            continue
        ok = area.copy()
        for w in p:
            b5, b7 = p[w]
            see = np.isfinite(b5) & np.isfinite(b7)
            cloud = ndi.binary_opening(see & (b5 > 0.25), iterations=1)
            ok &= see & (ndi.distance_transform_edt(~cloud) * PX > 1500 if cloud.any() else True)
        water = {w: ok & (p[w][1] < 0.10) & (p[w][1] < p[w][0]) for w in p}
        near = {w: ndi.distance_transform_edt(~water[w]) * PX <= 300 if water[w].any() else np.zeros(SHAPE, bool) for w in p}
        new, lost = water["after"] & ~near["before"], water["before"] & ~near["after"]
        k = PX * PX / 1e6
        out[path] = dict(before=before[-8:], after=after[-8:], lining_up=notes, seen_km2=round(float(ok.sum() * k)),
                         water_before_km2=round(float(water["before"].sum() * k), 1), water_after_km2=round(float(water["after"].sum() * k), 1),
                         new_km2=round(float(new.sum() * k), 1), lost_km2=round(float(lost.sum() * k), 1))
        keep.update({f"new_{path}": new, f"ok_{path}": ok, f"after_{path}": water["after"], f"before_{path}": water["before"]})
        for w in p:
            keep[f"b5_{w}_{path}"], keep[f"b7_{w}_{path}"] = (np.clip(np.nan_to_num(x) * 500, 0, 255).astype("u1") for x in p[w])
        print(path, json.dumps(out[path]), flush=True)
    new, lost = (sum(v[k] for v in out.values()) for k in ("new_km2", "lost_km2"))
    out["result"] = "PASS" if new >= 100 and new >= 3 * lost else "NO SUPPORT" if new < 20 else "UNCLEAR"
    out["new_km2"], out["lost_km2"] = round(new, 1), round(lost, 1)
    np.savez_compressed(ROOT / "data/external/landsat_maps.npz", **keep)
    (ROOT / "results/test3.json").write_text(json.dumps(out, indent=1))
    print(out["result"], new, lost)


if __name__ == "__main__":
    main()
