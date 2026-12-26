"""Writes the compact files in data/ that verify.py reads, from the downloaded pictures and the results of the other programs."""
import csv
import glob
import json
import re

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

import landsat as L
from lineup import line_up
from scams import ROOT
from sheet import places

REF = "LM02_L1TP_133036_19750909"
LAKE = {"1975-05-06": "LM02_L1TP_133036_19750506", "1975-06-29": "LM02_L1TP_133036_19750629", "1975-07-16": "LM02_L1TP_132036_19750716", "1975-08-21": "LM02_L1TP_132036_19750821",
        "1975-08-22": "LM02_L1GS_133036_19750822", "1975-09-09": REF, "1975-10-15": "LM02_L1TP_133036_19751015", "1976-06-23": "LM02_L1TP_133036_19760623",
        "1976-07-29": "LM02_L1TP_133036_19760729", "1979-08-10": "LM03_L1TP_133036_19790810", "1979-09-06": "LM02_L1TP_133036_19790906", "1981-11-15": "LM03_L1GS_133036_19811115"}
BAND_4 = ("1975-06-29", "1975-08-22", "1975-09-09")
BAND_6 = ("1975-08-22", "1976-06-23", "1981-11-15")
WHOLE = ("1975-06-29", "1975-08-22")


def counts(scene, b):
    """The stored numbers of one band on the common grid (0 where there is no picture), and the two numbers that turn them into reflectance."""
    name = glob.glob(str(L.SRC / f"{scene}*_B{b}.TIF"))[0]
    mtl = open(glob.glob(str(L.SRC / f"{scene}*_MTL.txt"))[0]).read()
    get = lambda k: float(re.search(rf"\b{k} = (\S+)", mtl).group(1))
    sun = np.sin(np.radians(get("SUN_ELEVATION")))
    out = np.zeros(L.SHAPE, "f4")
    with rasterio.open(name) as f:
        reproject(f.read(1).astype("f4"), out, src_transform=f.transform, src_crs=f.crs, dst_transform=L.TO, dst_crs="EPSG:32649", src_nodata=0, dst_nodata=0, resampling=Resampling.nearest)
    return out, (get(f"REFLECTANCE_MULT_BAND_{b}") / sun, get(f"REFLECTANCE_ADD_BAND_{b}") / sun)


def main():
    lat, lon = places()
    box = (lat >= 33.50) & (lat <= 34.10) & (lon >= 113.95) & (lon <= 114.78)
    ys, xs = np.nonzero(box)
    cut = np.s_[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
    ref = [L.band(REF, b) for b in (5, 7)]
    lake, whole, scale = {}, {}, {}
    for d, scene in LAKE.items():
        bands = [5, 7] + ([4] if d in BAND_4 else []) + ([6] if d in BAND_6 else [])
        dn = {}
        for b in bands:
            dn[b], scale[f"{d} band {b}"] = counts(scene, b)
        if scene != REF:
            tile = dict(SIZE=384, STEP=192, REACH=60) if "_132036_" in scene else {}
            got, note = line_up(ref, [L.band(scene, b) for b in (5, 7)], [dn[b] for b in bands], **tile)
            dn = {b: np.nan_to_num(x) for b, x in zip(bands, got[2:])}
        for b in bands:
            lake[f"{d}_{b}"] = dn[b][cut].astype("u1")
            if d in WHOLE and b in (5, 7):
                whole[f"{d}_{b}"] = dn[b].astype("u1")
        print(d, bands, flush=True)
    np.savez_compressed(ROOT / "data/landsat_lake.npz", first_row=ys.min(), first_column=xs.min(), **lake)
    np.savez_compressed(ROOT / "data/landsat_two_dates.npz", **whole)
    (ROOT / "data/landsat_scale.json").write_text(json.dumps({"scenes": LAKE, "reflectance = first * number + second": scale}, indent=1) + "\n")

    rows = json.load(open(ROOT / "results/after_all_years.json"))["rows"]
    with open(ROOT / "data/landsat_all_dates.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["date", "scene", "part_of_lake_seen", "part_of_seen_lake_that_is_water", "note"])
        for r in rows:
            s = r["scene"][-8:]
            w.writerow([f"{s[:4]}-{s[4:6]}-{s[6:]}", r["scene"], r.get("sheet_seen", ""), r.get("sheet_wet", ""), r.get("note", "")])

    z, short = np.load(ROOT / "results/scams_net_long.npz"), np.load(ROOT / "results/scams_net.npz")
    np.savez_compressed(ROOT / "data/scams_passes.npz", day=z["t"], night=z["night"], tb31=z["v31"], tb22=z["v22"], inland=short["land"])
    e = np.load(ROOT / "results/esmr_years.npz")
    np.savez_compressed(ROOT / "data/esmr_nights.npz", **{k: e[k] for k in e.files})
    storms = json.load(open(ROOT / "results/test2a.json"))["events"]
    with open(ROOT / "data/storms.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gauge", "station", "lat", "lon", "last_wet_day", "mm_in_3_days"])
        for s in storms:
            w.writerow([s["gauge"], s["id"], s["lat"], s["lon"], s["last_wet_day"], s["mm_in_3_days"]])
    rivers()


def rivers():
    river = json.load(open(ROOT / "data/external/rivers.json"))["elements"] + json.load(open(ROOT / "data/external/rivers_south.json"))["elements"]
    river = list({x["id"]: x for x in river}.values())
    keep = {"沙河": "Sha", "沙颍河": "Sha", "颍河": "Ying", "清流河": "Qingliu", "贾鲁河": "Jialu", "洪河": "Hong", "汝河": "Ru", "淮河": "Huai"}
    with open(ROOT / "data/rivers.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["river", "line", "lat", "lon"])
        for n, x in enumerate(river):
            if x["tags"]["name"] in keep:
                for g in x["geometry"]:
                    w.writerow([keep[x["tags"]["name"]], n, round(g["lat"], 5), round(g["lon"], 5)])


if __name__ == "__main__":
    main()
