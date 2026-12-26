"""After the verdict: is the sheet of water of 22 August 1975 also in the picture of 21 August (another path, one day earlier)? And how far does its area hang on the limits?"""
import json

import numpy as np
from scipy import ndimage as ndi

import landsat as L
from lineup import line_up
from scams import ROOT

K = L.PX ** 2 / 1e6


def main():
    z = np.load(ROOT / "data/external/sheet_maps.npz")
    ref = [L.band("LM02_L1TP_133036_19750909", b) for b in (5, 7)]
    p = {}
    for d, s in (("21", "LM02_L1TP_132036_19750821"), ("22", "LM02_L1GS_133036_19750822"), ("16 July", "LM02_L1TP_132036_19750716")):
        p[d], note = line_up(ref, [L.band(s, b) for b in (5, 7)], **({} if d == "22" else dict(SIZE=384, STEP=192, REACH=60)))
        print(d, note, flush=True)
    wet = lambda q, a=0.10: (q[1] < a) & (q[1] < q[0])
    clear = lambda q: np.isfinite(q[0]) & np.isfinite(q[1]) & (ndi.distance_transform_edt(~ndi.binary_opening(np.nan_to_num(q[0]) > 0.25)) * L.PX > 1500)
    out = {}
    if p["21"] is not None:
        both = clear(p["21"]) & clear(p["22"])
        a, b = wet(p["21"]) & both, wet(p["22"]) & both
        near = lambda m: ndi.distance_transform_edt(~m) * L.PX <= 120
        s = z["sheet"] & both
        out["overlap"] = dict(seen_both_km2=round(float(both.sum() * K)), water_21_km2=round(float(a.sum() * K), 1), water_22_km2=round(float(b.sum() * K), 1),
                              of_21_near_22=round(float((a & near(b)).sum() / max(a.sum(), 1)), 2), of_22_near_21=round(float((b & near(a)).sum() / max(b.sum(), 1)), 2),
                              sheet_in_overlap_km2=round(float(s.sum() * K), 1), sheet_wet_on_21=round(float((s & wet(p["21"])).sum() / max(s.sum(), 1)), 2))
        if p["16 July"] is not None:
            m = s & clear(p["16 July"])
            out["overlap"]["sheet_wet_on_16_july"] = round(float((m & wet(p["16 July"])).sum() / max(m.sum(), 1)), 3)
    c = clear(p["22"])
    lat, lon = z["lat"], z["lon"]
    r = (lat > 33.4) & (lat < 34.2) & (lon < 115.3)
    out["area_by_limit_km2"] = {str(t): round(float((wet(p["22"], t) & c & r).sum() * K), 1) for t in (0.06, 0.08, 0.10, 0.12, 0.14)}
    # what the clouds hide: the sheet with the gaps over cloud left out, and the area hidden within its outline
    body = ndi.binary_closing(z["sheet"], iterations=25)
    out["outline_km2"] = round(float(body.sum() * K), 1)
    out["hidden_by_cloud_or_shadow_margin_in_outline_km2"] = round(float((body & ~c).sum() * K), 1)
    ys, xs = np.nonzero(z["sheet"])
    out["extent"] = dict(lat=[round(float(v), 2) for v in np.percentile(lat[z["sheet"]], (1, 99))], lon=[round(float(v), 2) for v in np.percentile(lon[z["sheet"]], (1, 99))])
    (ROOT / "results/after_two_days.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
