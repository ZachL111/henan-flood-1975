"""Test 2b: how deep can a drop from wet ground alone be? ERA5 soil moisture of the top 7 cm at the hours of the passes (public ARCO copy on Google Cloud)."""
import concurrent.futures as cf
import datetime as dt
import json
import urllib.request

import numcodecs
import numpy as np

from scams import FLOOD, NLA, NLO, ROOT, km, median

URL = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/volumetric_soil_water_layer_1/%d.0.0"
KEEP = ROOT / "data/soil_moisture_at_passes.npz"


def hour_number(t):
    when = dt.datetime(1975, 1, 1) + dt.timedelta(days=float(t) - 1)
    return round((when - dt.datetime(1900, 1, 1)).total_seconds() / 3600)


def fetch(h):
    r = urllib.request.Request(URL % h, headers={"User-Agent": "research-script/1.0"})
    g = np.frombuffer(numcodecs.Blosc().decode(urllib.request.urlopen(r, timeout=120).read()), "<f4").reshape(721, 1440)
    return g[np.round((90 - NLA) * 4).astype(int), np.round(NLO * 4).astype(int)]


def main():
    z = np.load(ROOT / "results/scams_net.npz")
    t, night, land = z["t"], z["night"], z["land"]
    if not KEEP.exists():
        with cf.ThreadPoolExecutor(8) as ex:
            np.savez_compressed(KEEP, t=t, soil=np.array(list(ex.map(fetch, [hour_number(x) for x in t]))))
    s = np.load(KEEP)["soil"].astype(float)
    ds = np.full(s.shape, np.nan)
    base = np.full((2, s.shape[1]), np.nan)
    for n in (False, True):
        b = median(s[(t >= 206) & (t < 218) & (night == n)], 3)
        ds[night == n] = s[night == n] - b
        base[int(n)] = b
    far = km(NLA, NLO, *FLOOD)
    f = int(np.flatnonzero((NLA == FLOOD[0]) & (NLO == FLOOD[1]))[0])
    use = (land & (far > 350))[None] & ((t >= 219) & (t < 246))[:, None]
    most = 0.50 - np.nanmean(base[:, f])
    peak = (t >= 225) & (t < 230)
    out = dict(soil_moisture_flood_node_before=round(float(np.nanmean(base[:, f])), 3), largest_change_possible=round(float(most), 3),
               era5_change_at_flood_node_13_17_august=round(float(np.nanmean(ds[peak, f])), 3), era5_highest_at_flood_node=round(float(np.nanmax(s[:, f])), 3))
    share = []
    for name, k in (("31.65 GHz", "c31"), ("22.235 GHz", "c22")):
        c = z[k].astype(float)
        m = use & np.isfinite(c) & np.isfinite(ds)
        slope, zero = np.polyfit(ds[m], c[m], 1)
        r = float(np.corrcoef(ds[m], c[m])[0, 1])
        drop = float(np.nanmean(c[peak, f]))
        wet = float(slope * most)
        share.append(wet / drop)
        wettest = m & (ds > np.nanpercentile(ds[m], 99))
        out[name] = dict(points=int(m.sum()), slope_K_per_unit=round(float(slope), 1), correlation=round(r, 3), greatest_drop_from_wet_ground_K=round(wet, 1), drop_13_17_august_K=round(drop, 1),
                         share=round(wet / drop, 2), mean_change_at_the_wettest_hundredth_K=round(float(c[wettest].mean()), 1), change_of_moisture_there=round(float(ds[wettest].mean()), 3))
    out["result"] = "PASS" if max(share) < 0.5 else "FAIL" if min(share) >= 1 else "UNCLEAR"
    (ROOT / "results/test2b.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
