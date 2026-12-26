"""The drops that made Test 6 fail: rain at the nearest gauges before and during each window. For information, the result stays."""
import json

import numpy as np

import rain
from scams import FLOOD, ROOT, km

ST = rain.stations()


def daily(i):
    import datetime as dt
    r = {}
    for line in open(rain.G / f"{i}.dly"):
        if line[11:15] == "1975" and line[17:21] == "PRCP":
            for d in range(31):
                v = int(line[21 + 8 * d:26 + 8 * d])
                if v != -9999 and line[27 + 8 * d] == " ":
                    r[dt.date(1975, int(line[15:17]), d + 1).timetuple().tm_yday] = v / 10
    return r


out = []
for r in json.load(open(ROOT / "results/test6.json"))["rows"]:
    for la, lo, a, b in r["where"]:
        near = sorted((float(km(la, lo, s[0], s[1])), i) for i, s in ST.items())[:3]
        g = []
        for d, i in near:
            x = daily(i)
            total = lambda p, q: round(sum(x.get(k, 0) for k in range(p, q)), 1)
            s = r["first_day"]
            g.append(dict(gauge=ST[i][2], km=round(d), baseline_mm=total(s - 15, s - 3), between_mm=total(s - 3, s), window_mm=total(s, s + 9), wettest_day=max(((x.get(k, 0), k) for k in range(s - 3, s + 9)))))
        out.append(dict(days=[r["first_day"], r["last_day"]], node=[la, lo], K=[a, b], km_from_flood=round(float(km(la, lo, *FLOOD))), gauges=g))
        print(json.dumps(out[-1]))
(ROOT / "results/test6_cases.json").write_text(json.dumps(out, indent=1))
