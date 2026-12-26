"""After the verdict: water in the place of the sheet of 22 August 1975 in every fairly clear Landsat picture of path 133, row 36, 1973 to 1983."""
import concurrent.futures as cf
import glob
import json
import os
import warnings

import numpy as np
from scipy import ndimage as ndi

import landsat as L
from lineup import line_up
from scams import ROOT

warnings.simplefilter("ignore")
K = L.PX ** 2 / 1e6
REF = "LM02_L1TP_133036_19750909"


def one(scene):
    z = np.load(ROOT / "data/external/sheet_maps.npz")
    lat, lon, sheet = z["lat"], z["lon"], z["sheet"]
    box = (lat >= 33.6) & (lat <= 34.05) & (lon >= 114.1) & (lon <= 114.65)
    try:
        pic = [L.band(scene, b) for b in (5, 7)]
    except (IndexError, AttributeError) as e:
        return dict(scene=scene, note="file or numbers missing: " + str(e)[:60])
    if scene != REF:
        pic, note = line_up([L.band(REF, b) for b in (5, 7)], pic)
        if pic is None:
            return dict(scene=scene, note="could not be lined up", tiles=note)
    b5, b7 = pic
    see = np.isfinite(b5) & np.isfinite(b7)
    cloud = ndi.binary_opening(np.nan_to_num(b5) > 0.25)
    clear = see & (ndi.distance_transform_edt(~cloud) * L.PX > 1500 if cloud.any() else True)
    wet = clear & (b7 < 0.10) & (b7 < b5)
    body, n = ndi.label(ndi.binary_closing(wet & box, iterations=2))
    size = np.bincount(body.ravel()) * K
    size[0] = 0
    return dict(scene=scene, sheet_seen=round(float((sheet & clear).sum() / sheet.sum()), 2), sheet_wet=round(float((sheet & wet).sum() / max((sheet & clear).sum(), 1)), 3),
                box_seen=round(float((box & clear).sum() / box.sum()), 2), box_water_km2=round(float((box & wet).sum() * K), 1), largest_body_km2=round(float(size.max()), 1))


def main():
    names = sorted({"_".join(os.path.basename(f).split("_")[:4]) for f in glob.glob(str(L.SRC / "LM0*_133036_*_B7.TIF"))}, key=lambda s: s[-8:])
    with cf.ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(one, names))
    used = [r for r in rows if r.get("sheet_seen", 0) >= 0.5]
    other = [r for r in used if not r["scene"].endswith("19750822")]
    out = dict(pictures=len(rows), used=len(used), greatest_share_on_another_date=max(other, key=lambda r: r["sheet_wet"]), greatest_body_on_another_date=max(other, key=lambda r: r["largest_body_km2"]), rows=rows)
    (ROOT / "results/after_all_years.json").write_text(json.dumps(out, indent=1))
    for r in rows:
        print(r)
    print({k: v for k, v in out.items() if k != "rows"})


if __name__ == "__main__":
    main()
