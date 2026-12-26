"""Test 3b: is the microwave signal of ESMR (Nimbus 5) lowest where the Landsat picture of 22 August 1975 shows new water? Cells of 0.25 degrees."""
import json

import numpy as np
from scipy import stats

from scams import ROOT

AUGUST = ("g_1975m0820t145615", "g_1975m0820t163855", "g_1975m0822t151027", "g_1975m0826t154123")
MAY = ("g_1975m0528t160103", "g_1975m0530t161735", "g_1975m0601t163543")


def main():
    g = np.load(ROOT / "data/package/esmr_grids.npz")
    z = np.load(ROOT / "data/external/sheet_maps.npz")
    base = np.nanmean([g[k] for k in MAY], 0)
    each = np.array([g[k] - base for k in AUGUST])
    nights = np.array([np.nanmean(each[:2], 0), each[2], each[3]])
    change = np.nanmean(nights, 0)
    rows = []
    for i, la in enumerate(g["glat"]):
        for j, lo in enumerate(g["glon"]):
            c = (np.abs(z["lat"] - la) <= 0.125) & (np.abs(z["lon"] - lo) <= 0.125)
            if not c.any():
                continue
            full = (0.25 * 111200) ** 2 * np.cos(np.radians(la)) / 3600
            seen = (c & z["both"]).sum() / full
            if seen >= 0.5 and np.isfinite(change[i, j]):
                rows.append(dict(lat=float(la), lon=float(lo), seen=round(float(seen), 2), new_water=round(float((c & z["new"]).sum() / (c & z["both"]).sum()), 4),
                                 change_K=round(float(change[i, j]), 1), nights=int(np.isfinite(nights[:, i, j]).sum())))
    w, k = (np.array([r[n] for r in rows]) for n in ("new_water", "change_K"))
    rho, p = stats.spearmanr(w, k)
    out = dict(cells=len(rows), rank_correlation=round(float(rho), 2), chance=round(float(p), 3), result="SUPPORT" if rho <= -0.4 else "NO SUPPORT", cells_list=rows)
    (ROOT / "results/test3b.json").write_text(json.dumps(out, indent=1))
    print({a: b for a, b in out.items() if a != "cells_list"})
    for r in sorted(rows, key=lambda r: -r["new_water"]):
        print(r)


if __name__ == "__main__":
    main()
