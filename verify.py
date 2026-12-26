#!/usr/bin/env python3
"""Verifier for "The Henan Flood of August 1975 in Satellite Data".

Recomputes the following numbers of the paper from the files in data/:

  Section 2  the lake in the Landsat 2 picture of 22 August 1975: its area, the
             comparison with 29 June, the picture of 21 August, other dates, and
             two pictures with faults in band 7
  Section 3  the microwave maps of Nimbus 5 against August 1973 and 1974, and
             the rain of August 1975
  Section 4  the microwave signal of Nimbus 6: its place and depth, other
             storms, wet ground, and the same measure at other times

Usage:
    python3 -I -B verify.py

Python 3.9 or later with NumPy and SciPy. Takes about 20 seconds.
"""
import csv
import json
import warnings
from pathlib import Path

import numpy as np
from scipy import ndimage

DATA = Path(__file__).resolve().parent / "data"
warnings.simplefilter("ignore", RuntimeWarning)          # means of empty cells

POINT = 60.0                                             # side of a Landsat point, m
EAST, NORTH = 685000.0, 3792000.0                        # corner of the common grid, UTM zone 49
KM2 = POINT ** 2 / 1e6
WATER, CLOUD = 0.10, 0.25                                # limits of reflectance in bands 7 and 5
CLOUD_MARGIN, NEIGHBOUR = 1500.0, 300.0                  # m
LEFT_OUT = ("1973m0810t154925", "1973m0829t154333", "1974m0811t154921")   # nights of Nimbus 5 with faults
FLOOD = (33.0, 114.5)                                    # place expected for the signal of Nimbus 6

passed, failed = [], []


def check(label, value, expected, tolerance=0.0):
    """Compares a recomputed value, or a tuple of values, with the paper."""
    values, printed = np.atleast_1d(value).astype(float), np.atleast_1d(expected).astype(float)
    good = len(values) == len(printed) and bool(np.all(np.abs(values - printed) <= tolerance + 1e-9))
    (passed if good else failed).append(label)
    shown = " ".join(f"{v:.3f}".rstrip("0").rstrip(".") for v in values)
    print(f"  [{'PASS' if good else 'FAIL'}] {label}: {shown}" + ("" if good else f", the paper has {expected}"))


def distance(lat1, lon1, lat2, lon2):
    """Great-circle distance in km."""
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2
    return 12742 * np.arcsin(np.sqrt(h))


def degrees(east, north):
    """Latitude and longitude of a point of UTM zone 49 (WGS 84), series of Krueger."""
    n = 1 / (2 * 298.257223563 - 1)
    radius = 6378137 / (1 + n) * (1 + n ** 2 / 4 + n ** 4 / 64)
    xi, eta = north / (0.9996 * radius), (east - 500000) / (0.9996 * radius)
    x, y = xi, eta
    for k, beta in enumerate((n / 2 - 2 * n ** 2 / 3 + 37 * n ** 3 / 96, n ** 2 / 48 + n ** 3 / 15, 17 * n ** 3 / 480), 1):
        x = x - beta * np.sin(2 * k * xi) * np.cosh(2 * k * eta)
        y = y - beta * np.cos(2 * k * xi) * np.sinh(2 * k * eta)
    chi = np.arcsin(np.sin(x) / np.cosh(y))
    lat = chi
    for k, delta in enumerate((2 * n - 2 * n ** 2 / 3 - 2 * n ** 3, 7 * n ** 2 / 3 - 8 * n ** 3 / 5, 56 * n ** 3 / 15), 1):
        lat = lat + delta * np.sin(2 * k * chi)
    return np.degrees(lat), 111 + np.degrees(np.arctan2(np.sinh(y), np.cos(x)))


def grid(shape, row=0, column=0):
    r, c = np.mgrid[row:row + shape[0], column:column + shape[1]]
    return degrees(EAST + (c + 0.5) * POINT, NORTH - (r + 0.5) * POINT)


# Section 2: Landsat -------------------------------------------------------------------------------

SCALE = json.loads((DATA / "landsat_scale.json").read_text())["reflectance = first * number + second"]


def reflectance(numbers, date, band):
    first, second = SCALE[f"{date} band {band}"]
    return np.where(numbers > 0, first * numbers.astype(float) + second, np.nan)


def far_from(mask, metres):
    return ndimage.distance_transform_edt(~mask) * POINT > metres if mask.any() else np.ones(mask.shape, bool)


def clear_and_water(red, infrared, area=True):
    """Points that can be used (not within 1.5 km of a cloud), and those of them that are water."""
    seen = np.isfinite(red) & np.isfinite(infrared) & area
    clear = seen & far_from(ndimage.binary_opening(seen & (red > CLOUD)), CLOUD_MARGIN)
    return clear, clear & (infrared < WATER) & (infrared < red)


def landsat():
    print("Section 2: Landsat")
    two = np.load(DATA / "landsat_two_dates.npz")
    lat, lon = grid(two["1975-06-29_5"].shape)
    area = (lat >= 33.4) & (lat <= 34.2) & (lon >= 113.0) & (lon <= 116.6)
    clear, water = {}, {}
    for d in ("1975-06-29", "1975-08-22"):
        clear[d], water[d] = clear_and_water(*(reflectance(two[f"{d}_{b}"], d, b) for b in (5, 7)), area)
    june, august = water["1975-06-29"], water["1975-08-22"]
    both = clear["1975-06-29"] & clear["1975-08-22"]
    new, lost = august & both & far_from(june, NEIGHBOUR), june & both & far_from(august, NEIGHBOUR)
    check("land compared between 29 June and 22 August, square km", both.sum() * KM2, 5493, 1)
    check("new and lost water, square km", (new.sum() * KM2, lost.sum() * KM2), (160.9, 0.8), 0.1)

    def bodies(water):
        """Water that forms bodies of at least 1 square km within 40 km of 33.8 N, 114.3 E, and the largest body."""
        label, _ = ndimage.label(ndimage.binary_closing(water, iterations=2) & (distance(lat, lon, 33.8, 114.3) <= 40))
        size = np.bincount(label.ravel()) * KM2
        size[0] = 0
        return (size >= 1)[label] & water, size.max()

    lake, largest = bodies(august)
    check("the lake: area, largest body, square km", (lake.sum() * KM2, largest), (157.8, 133.1), 0.1)
    check("its centre, degrees", (lat[lake].mean(), lon[lake].mean()), (33.79, 114.27), 0.006)

    red, infrared = (reflectance(two[f"1975-08-22_{b}"], "1975-08-22", b) for b in (5, 7))
    areas = [bodies(clear["1975-08-22"] & (infrared < limit) & (infrared < red))[0].sum() * KM2 for limit in (0.06, 0.08, 0.12, 0.14)]
    check("its area with limits of 0.06, 0.08, 0.12 and 0.14 in band 7, square km", areas, (107.7, 134.9, 175.8, 194.4), 0.1)

    crops = np.load(DATA / "landsat_lake.npz")
    row, column = int(crops["first_row"]), int(crops["first_column"])
    shape = crops["1975-08-22_5"].shape
    lake = lake[row:row + shape[0], column:column + shape[1]]
    get = lambda d, b: reflectance(crops[f"{d}_{b}"], d, b)
    share = {}
    for d in ("1975-05-06", "1975-06-29", "1975-09-09", "1975-10-15", "1976-07-29", "1979-08-10", "1979-09-06"):
        c, w = clear_and_water(get(d, 5), get(d, 7))
        share[d] = (w & lake).sum() / (c & lake).sum()
    check("water in its place on 6 May, 29 June, 9 September, 15 October 1975", [share[d] for d in list(share)[:4]], (0.000, 0.002, 0.003, 0.055), 0.0011)
    check("and on 29 July 1976, 10 August and 6 September 1979", [share[d] for d in list(share)[4:]], (0.006, 0.002, 0.016), 0.0011)

    c21, w21 = clear_and_water(get("1975-08-21", 5), get("1975-08-21", 7))
    c22, w22 = clear_and_water(get("1975-08-22", 5), get("1975-08-22", 7))
    c16, w16 = clear_and_water(get("1975-07-16", 5), get("1975-07-16", 7))
    part = lake & c21 & c22
    check("lake in the picture of 21 August, square km", part.sum() * KM2, 4.1, 0.1)
    check("water there on 21 August and on 16 July", ((part & w21).sum() / part.sum(), (part & c16 & w16).sum() / (part & c16).sum()), (0.88, 0.0), 0.006)

    dates = [r for r in csv.DictReader(open(DATA / "landsat_all_dates.csv")) if r["part_of_lake_seen"] and float(r["part_of_lake_seen"]) >= 0.5]
    wet = {r["date"]: float(r["part_of_seen_lake_that_is_water"]) for r in dates}
    check("pictures of 1973 to 1983 that show at least half of its place (from a table)", len(wet), 44)
    check("of these, from July to September", sum(d[5:7] in ("07", "08", "09") for d in wet), 8)
    check("of these, with water in more than 0.06 of it", sorted(int(d.replace("-", "")) for d, v in wet.items() if v > 0.06), (19750822, 19760623, 19811115))
    c, w = clear_and_water(get("1976-06-23", 5), get("1976-06-23", 7))
    check("23 June 1976: water by the rule in the land around the lake", (w & ~lake).sum() / (c & ~lake).sum(), 0.52, 0.03)
    for d, printed in (("1975-08-22", (0.116, 0.087, 0.051, 0.915)), ("1976-06-23", (0.152, 0.166, 0.034, 0.226)), ("1981-11-15", (0.135, 0.157, 0.154, 0.004))):
        c, w = clear_and_water(get(d, 5), get(d, 7))
        m = c & lake & np.isfinite(get(d, 6))
        if d != "1981-11-15":
            check(f"{d}: part of the place where band 6 is below 0.10", (get(d, 6)[m] < WATER).mean(), {"1975-08-22": 0.76, "1976-06-23": 0.01}[d], 0.006)
        check(f"{d}: medians of bands 5, 6, 7, and water in both infrared bands", [np.median(get(d, b)[m]) for b in (5, 6, 7)] + [(w & (get(d, 6) < get(d, 5)))[m].mean()], printed, 0.0016)


# Section 3: Nimbus 5 ------------------------------------------------------------------------------

def nimbus5():
    print("Section 3: Nimbus 5")
    z = np.load(DATA / "esmr_nights.npz")
    lat, lon = z["glat"][:, None], z["glon"][None]
    box = (lat >= 31.9) & (lat <= 33.9) & (lon >= 113.5) & (lon <= 116.5)
    nights = [k for k in z.files if k[0] == "1"]
    other, flood = [k for k in nights if k[:4] != "1975" and k not in LEFT_OUT], [k for k in nights if k[:4] == "1975"]
    mean = lambda keys: np.nanmean([z[k] for k in keys], 0)
    usual = mean(other)
    rest = {k: np.nanmean((z[k] - mean([q for q in other if q != k]))[box]) for k in other}
    check("nights of 1973, of 1974, of August 1975", (sum(k[:4] == "1973" for k in other), sum(k[:4] == "1974" for k in other), len(flood)), (1, 16, 4))
    check("the box on 22, 26, 28, 30 August 1975, K", [np.nanmean((z[k] - usual)[box]) for k in flood], (-17.9, -15.0, -12.0, -11.6), 0.06)
    check("lowest and highest of the other nights, K", (min(rest.values()), max(rest.values())), (-5.4, 6.4), 0.06)
    for name, area, printed, lowest in (("plain, 32.5 to 33.7 N, 114.0 to 115.3 E", (32.5, 33.7, 114.0, 115.3), (-24.1, -17.2, -13.5, -13.2), -6.2),
                                        ("east, 32.3 to 33.3 N, 115.6 to 117.2 E", (32.3, 33.3, 115.6, 117.2), (-25.0, -21.8, -14.3, -18.1), -9.7),
                                        ("south, 31.3 to 32.1 N, 113.6 to 115.2 E", (31.3, 32.1, 113.6, 115.2), (-11.8, -12.4, -10.4, -6.0), -6.1),
                                        ("hills, 32.5 to 33.7 N, 112.0 to 113.2 E", (32.5, 33.7, 112.0, 113.2), (-0.1, -5.3, 0.4, -2.5), -4.1)):
        b = (lat >= area[0]) & (lat <= area[1]) & (lon >= area[2]) & (lon <= area[3])
        own = [np.nanmean((z[k] - usual)[b]) for k in flood]
        least = min(np.nanmean((z[k] - mean([q for q in other if q != k]))[b]) for k in other)
        check(f"{name}: the four nights, and the lowest other night, K", own + [least], printed + (lowest,), 0.06)
    d = z[flood[0]] - usual
    cell = lambda la, lo: d[np.flatnonzero(z["glat"] == la)[0], np.flatnonzero(z["glon"] == lo)[0]]
    check("22 August beside the lake (33.75 and 33.5 N, 114.5 E), K", (cell(33.75, 114.5), cell(33.5, 114.5)), (-25, -28), 0.5)
    check("22 August on the plain (33.25 N, 114.5 and 115.0 E), K", (cell(33.25, 114.5), cell(33.25, 115.0)), (-31, -34), 0.7)
    first = np.load(DATA / "esmr_grids_first.npz")
    for k, printed in (("g_1975m0528t014327", (-16.6, -26.5)), ("g_1975m0528t160103", (4.4, 8.7))):
        value = [np.nanmean(first[k][(lat >= a) & (lat <= b) & (lon >= c) & (lon <= e)]) for a, b, c, e in ((32.5, 33.7, 114.0, 115.3), (32.3, 33.3, 115.6, 117.2))]
        check(f"28 May 1975, {'day' if 't01' in k else 'night'} pass: plain and east against the northern plain, K", value, printed, 0.06)


# Section 4: Nimbus 6 ------------------------------------------------------------------------------

def median(values, least=3):
    return np.where(np.isfinite(values).sum(0) >= least, np.nanmedian(values, 0), np.nan)


def rain():
    print("Section 3: rain in August 1975")
    gauges = {r["gauge"]: r for r in csv.DictReader(open(DATA / "rain_august_1975.csv"))}
    total = lambda name, first, last: sum(float(gauges[name][f"aug_{d}"] or 0) for d in range(first, last + 1))
    check("Zhumadian, 4 to 8, 14 to 22, 17 to 22, 23 to 30 August, mm", [total("Zhumadian", *d) for d in ((4, 8), (14, 22), (17, 22), (23, 30))], (427.0, 7.3, 1.6, 3.6), 0.05)
    check("Bengbu, 14 to 22 August, mm", total("Bengbu", 14, 22), 222.8, 0.05)
    check("Huoshan, 13 to 21 August, mm", total("Huoshan", 13, 21), 437.1, 0.05)


def nimbus6():
    print("Section 4: Nimbus 6")
    z = np.load(DATA / "scams_passes.npz")
    day, night, inland = z["day"], z["night"], z["inland"]
    lat, lon = (x.ravel() for x in np.meshgrid(np.arange(24, 42.01, 0.5), np.arange(104, 126.01, 0.5), indexing="ij"))
    away = distance(lat, lon, *FLOOD)
    far = inland & (away > 400)
    here = int(np.flatnonzero((lat == FLOOD[0]) & (lon == FLOOD[1]))[0])

    def changes(first):
        """Change of each pass against the 12 days that end 3 days before the day `first`, day and night apart."""
        out = []
        for tb in (z["tb31"].astype(float), z["tb22"].astype(float)):
            c = np.full(tb.shape, np.nan)
            for n in (False, True):
                before = (day >= first - 15) & (day < first - 3) & (night == n)
                c[night == n] = tb[night == n] - median(tb[before])
            out.append(c - np.nanmedian(np.where(far, c, np.nan), 1)[:, None])
        return out

    def window(first):
        use = (day >= first) & (day < first + 9)
        out = []
        for c in changes(first):
            enough = np.isfinite(c[use]).sum(0) >= 5
            out.append(np.where(inland & enough, np.nanmean(c[use], 0), np.nan))
        return out

    flood = window(221)                                  # 9 to 17 August
    for name, d, printed in (("31.65", flood[0], (-14.80, 46.6, -8.35, 1.77)), ("22.235", flood[1], (-9.54, 0.0, -6.65, 1.43))):
        low, other = np.nanargmin(d), np.nanargmin(np.where(far, d, np.nan))
        check(f"{name} GHz: lowest value K, km from 33.0 N 114.5 E, lowest far value K, ratio", (d[low], away[low], d[other], d[low] / d[other]), printed, 0.05)
    limit = [d[here] for d in flood]
    check("the values at 33.0 N, 114.5 E, K", limit, (-13.88, -9.54), 0.006)

    c = changes(221)
    on = lambda first, last: np.nanmean(c[0][(day >= first) & (day < last + 1), here])
    check("31.65 GHz at 33.0 N, 114.5 E on 6 August, on 7 August, and on 26 to 29 August, K", (on(218, 218), on(219, 219), on(238, 241)), (1.3, -14.9, 2.1), 0.1)
    after = lambda values, node, last: np.nanmean(values[(day >= last + 5) & (day < last + 10), node])
    storms = list(csv.DictReader(open(DATA / "storms.csv")))
    drop = []
    for s in storms:
        node = int(distance(lat, lon, float(s["lat"]), float(s["lon"])).argmin())
        drop.append([after(x, node, int(s["last_wet_day"])) for x in c])
    own = [after(x, here, 220) for x in c]
    check("other storms", len(storms), 9)
    check("5 to 9 days after the rain: the flood, K", own, (-13.8, -10.8), 0.06)
    check("deepest of the other storms, K", np.min(drop, 0), (-6.9, -5.7), 0.06)

    e = np.load(DATA / "soil_moisture_at_passes.npz")
    keep = np.isin(np.round(day, 6), np.round(e["t"], 6))
    soil, days, dark = e["soil"].astype(float), day[keep], night[keep]
    wetter, before = np.full(soil.shape, np.nan), []
    for n in (False, True):
        b = median(soil[(days >= 206) & (days < 218) & (dark == n)])
        wetter[dark == n] = soil[dark == n] - b
        before.append(b[here])
    use = (inland & (away > 350))[None] & ((days >= 219) & (days < 246))[:, None]
    part = []
    for x in c:
        v = x[keep]
        m = use & np.isfinite(v) & np.isfinite(wetter)
        slope = np.polyfit(wetter[m], v[m], 1)[0]
        part.append(slope * (0.50 - np.mean(before)) / np.nanmean(v[(days >= 225) & (days < 230), here]))
    check("part of the drop that saturated ground gives", part, (0.34, 0.37), 0.006)

    hits, places = [], set()
    starts = range(182, 297, 3)
    for first in starts:
        d31, d22 = window(first)
        ok = ~((first <= 245 and first + 8 >= 219) & (away <= 350))
        low = ok & (d31 <= limit[0]) & (d22 <= limit[1])
        if low.any():
            hits.append(first)
            places |= {(lat[k], lon[k]) for k in np.flatnonzero(low)}
    check("other windows of nine days, and those with a drop as deep in both channels", (len(starts), len(hits)), (39, 5))
    check("first days of these windows", hits, (194, 197, 242, 245, 257))
    check("nodes at which this happens", len(places), 4)


if __name__ == "__main__":
    landsat()
    nimbus5()
    rain()
    nimbus6()
    print(f"\n{len(passed)} checks passed, {len(failed)} failed")
    raise SystemExit(bool(failed))
