"""Test 2a: is the drop after other heavy rains as deep and as lasting? Rain gauges of GHCN-Daily, 25 July to 2 September 1975."""
import datetime as dt
import json
import pathlib

import numpy as np

from scams import FLOOD, NLA, NLO, ROOT, km

G = ROOT / "data/external/ghcn"
FIRST, LAST = 206, 245                                    # days of the year


def stations():
    out = {}
    for line in open(G / "stations.txt", encoding="latin1"):
        out[line[:11]] = (float(line[12:20]), float(line[21:30]), line[41:71].strip().title())
    return {i: out[i] for i in (G / "use.txt").read_text().split()}


def rain(i):
    """Daily rain in mm for the days FIRST - 5 to LAST + 5; missing days are NaN."""
    r = {}
    for line in open(G / f"{i}.dly"):
        if line[11:15] == "1975" and line[17:21] == "PRCP" and line[15:17] in ("07", "08", "09"):
            for d in range(31):
                v, q = int(line[21 + 8 * d:26 + 8 * d]), line[27 + 8 * d]
                if v != -9999 and q == " ":
                    r[dt.date(1975, int(line[15:17]), d + 1).timetuple().tm_yday] = v / 10
    return r


def storms(r):
    """Storms of one gauge: 3 days with at least 100 mm in all; the end is the last day with 25 mm or more, as long as no two days without such rain lie between."""
    days, out, d = r, [], FIRST
    while d <= LAST - 2:
        s = sum(days.get(x, 0) for x in (d, d + 1, d + 2))
        if s >= 100:
            best = max(range(d, d + 3), key=lambda k: sum(days.get(x, 0) for x in (k, k + 1, k + 2)))
            end = max(x for x in range(best, best + 3) if days.get(x, 0) >= 25)
            while any(days.get(x, 0) >= 25 for x in (end + 1, end + 2)):
                end = max(x for x in (end + 1, end + 2) if days.get(x, 0) >= 25)
            out.append((best, end, sum(days.get(x, 0) for x in (best, best + 1, best + 2))))
            d = end + 3
        else:
            d += 1
    return out


def main():
    z = np.load(ROOT / "results/scams_net.npz")
    t, land = z["t"], z["land"]
    after = lambda c, node, end: c[(t >= end + 5) & (t < end + 10), node]
    st, events, flood = stations(), [], []
    for i, (la, lo, name) in st.items():
        far = km(la, lo, *FLOOD)
        node = int(km(NLA, NLO, la, lo).argmin())
        for first, end, mm in storms(rain(i)):
            e = dict(gauge=name, id=i, lat=la, lon=lo, km_from_flood=round(float(far)), first_day=first, last_wet_day=end, mm_in_3_days=round(mm, 1), node=node, inland=bool(land[node]))
            (flood if far <= 150 else events if far > 350 else []).append(e)
    events.sort(key=lambda e: -e["mm_in_3_days"])
    kept = []
    for e in events:
        if e["inland"] and not any(km(e["lat"], e["lon"], k["lat"], k["lon"]) < 150 and abs(e["first_day"] - k["first_day"]) <= 3 for k in kept):
            kept.append(e)
    fnode = int(np.flatnonzero((NLA == FLOOD[0]) & (NLO == FLOOD[1]))[0])
    fend = max(f["last_wet_day"] for f in flood if f["first_day"] <= 220) if flood else None
    for e in kept + [dict(node=fnode, last_wet_day=fend, gauge="FLOOD")] if fend else kept:
        for k, c in (("K_31", "c31"), ("K_22", "c22")):
            v = after(z[c], e["node"], e["last_wet_day"])
            v = v[np.isfinite(v)]
            e[k], e["passes"] = (round(float(v.mean()), 2), len(v)) if len(v) else (None, 0)
        if e["gauge"] == "FLOOD":
            F = e
    valid = [e for e in kept if e["passes"] >= 3 and e["last_wet_day"] + 10 <= 246]
    low = [e for e in valid if e["K_31"] <= F["K_31"] and e["K_22"] <= F["K_22"]]
    above = all(e["K_31"] > F["K_31"] and e["K_22"] > F["K_22"] for e in valid)
    res = "UNCLEAR" if len(valid) < 5 else "PASS" if above else "FAIL" if len(low) * 5 >= len(valid) else "UNCLEAR"
    out = dict(result=res, flood=F, flood_gauges=flood, events=valid, as_low_as_the_flood=len(low), left_out=[e for e in kept if e not in valid])
    (ROOT / "results/test2a.json").write_text(json.dumps(out, indent=1))
    print(res, "flood", F)
    for f in flood:
        print("  flood gauge", f["gauge"], f["first_day"], f["last_wet_day"], f["mm_in_3_days"])
    for e in valid:
        print("  %-14s %4d km  days %d-%d %6.1f mm  %6.2f %6.2f K  n=%d" % (e["gauge"][:14], e["km_from_flood"], e["first_day"], e["last_wet_day"], e["mm_in_3_days"], e["K_31"], e["K_22"], e["passes"]))
    print("left out", [(e["gauge"], e["last_wet_day"], e["passes"]) for e in out["left_out"]])


if __name__ == "__main__":
    main()
