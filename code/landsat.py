"""Test 3: new open water in the Landsat 2 pictures of 21 and 22 August 1975, against 16 July and 4 August."""
import glob
import json
import re

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject, transform
from scipy import ndimage as ndi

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


def shift_between(a, b, size=512, reach=40):
    """Shift of picture b against a in points: median over tiles of the peak of the correlation of band 5 detail."""
    hp = lambda x: np.where(np.isfinite(x), x - ndi.uniform_filter(np.nan_to_num(x, nan=np.nanmedian(x)), 31), 0)
    A, B, found = hp(a), hp(b), []
    for i in range(0, SHAPE[0] - size + 1, size // 2):
        for j in range(0, SHAPE[1] - size + 1, size // 2):
            s = np.s_[i:i + size, j:j + size]
            if min(np.isfinite(a[s]).mean(), np.isfinite(b[s]).mean()) < 0.95:
                continue
            x, y = (np.clip(p[s], *np.percentile(p[s], (1, 99))) for p in (A, B))
            f = np.fft.fft2(x) * np.conj(np.fft.fft2(y))
            c = np.fft.fftshift(np.fft.ifft2(f / (np.abs(f) + 1e-9)).real)
            m = c[size // 2 - reach:size // 2 + reach + 1, size // 2 - reach:size // 2 + reach + 1]
            k = np.unravel_index(m.argmax(), m.shape)
            if m.max() > 8 * m.std():
                found.append((k[0] - reach, k[1] - reach))
    f = np.array(found)
    return np.median(f, 0), np.percentile(np.abs(f - np.median(f, 0)), 75, axis=0), len(f)


def main():
    yy, xx = np.mgrid[0:SHAPE[0]:20, 0:SHAPE[1]:20]
    lo, la = transform("EPSG:32649", "EPSG:4326", (E0 + (xx + 10) * PX).ravel(), (N1 - (yy + 10) * PX).ravel())
    up = lambda v: ndi.zoom(np.array(v).reshape(yy.shape), 20, order=1)[:SHAPE[0], :SHAPE[1]]
    lat, lon = up(la), up(lo)
    area = np.zeros(SHAPE, bool)
    area[:lat.shape[0], :lat.shape[1]] = (lat >= 33.4) & (lat <= 34.2) & (lon >= 113.0) & (lon <= 116.6)
    out, keep = {}, {}
    ball = lambda km_: ndi.distance_transform_edt
    for path, (before, after) in PAIRS.items():
        p = {}
        for w, scene in (("before", before), ("after", after)):
            b5, b7 = band(scene, 5), band(scene, 7)
            p[w] = [b5, b7]
        s, spread, n = shift_between(p["before"][0], p["after"][0])
        s = np.round(s).astype(int)
        p["after"] = [np.roll(x, tuple(s), (0, 1)) for x in p["after"]]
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
        out[path] = dict(before=before[-8:], after=after[-8:], shift_points=[int(x) for x in s], shift_spread=[float(x) for x in spread], tiles=n, seen_km2=round(float(ok.sum() * k)),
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
