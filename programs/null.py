"""Test 6: does a drop as deep as that of 9 to 17 August 1975 come without a flood? SCAMS, 16 June to 31 October 1975."""
import glob
import json
import os
import warnings

import numpy as np

from scams import FLOOD, NLA, NLO, RAW, ROOT, change, clean, km, load, net

warnings.simplefilter("ignore")
LIMIT = (-13.88, -9.54)


def main():
    listed = {line.split(",")[0] for line in open(ROOT / "data/manifest/raw_file_list.csv")}
    old = [f for f in glob.glob(RAW + "/Nimbus6-SCAMS_1975m*.TAP") if os.path.basename(f) in listed]
    new = glob.glob(str(ROOT / "data/external/nasa/Nimbus6-SCAMS_1975m*.TAP"))
    a, seen = [], 0
    files = [f for _, f in sorted({os.path.basename(f): f for f in old + new}.items())]
    for f in files:                                      # only scans that touch the region are kept, to save memory
        x = load([f])
        near = (x[:, 3] > 22) & (x[:, 3] < 44) & (x[:, 4] > 101) & (x[:, 4] < 129)
        x = x[np.isin(x[:, 1], np.unique(x[near, 1]))]
        x[:, 1] += seen
        seen += int(x[:, 1].max() - seen) + 1 if len(x) else 0
        a.append(x)
    a = np.concatenate(a)
    a = a[np.argsort(a[:, 0], kind="stable")]
    b, dropped = clean(a)
    t, night, v31, v22 = net(b)
    land = np.load(ROOT / "results/scams_net.npz")["land"]
    d = km(NLA, NLO, *FLOOD)
    far = land & (d > 400)
    rows = []

    def window(s):
        out, n = [], None
        for v in (v31, v22):
            c, _ = change(t, night, v, (s - 15.0, s - 3.0), None)
            c -= np.nanmedian(np.where(far, c, np.nan), 1)[:, None]
            use = (t >= s) & (t < s + 9)
            n = np.isfinite(c[use]).sum(0)
            out.append(np.where(land & (n >= 5), np.nanmean(c[use], 0), np.nan))
        return out

    check = window(221.0)
    f = (NLA == 33) & (NLO == 114.5)
    print("flood window again:", [round(float(x[f][0]), 2) for x in check])
    for s in range(182, 297, 3):
        D31, D22 = window(float(s))
        touch = s <= 245 and s + 8 >= 219
        ok = np.isfinite(D31) & np.isfinite(D22) & ~(touch & (d <= 350))
        low = ok & (D31 <= LIMIT[0]) & (D22 <= LIMIT[1])
        i = np.argmin(np.where(ok, np.maximum(D31 / -LIMIT[0], D22 / -LIMIT[1]), np.inf)) if ok.any() else None
        rows.append(dict(first_day=s, last_day=s + 8, touches_the_flood=bool(touch), nodes=int(ok.sum()), as_low=int(low.sum()), where=[[float(NLA[k]), float(NLO[k]), round(float(D31[k]), 1), round(float(D22[k]), 1)] for k in np.flatnonzero(low)],
                         nearest_to_it=None if i is None else [float(NLA[i]), float(NLO[i]), round(float(D31[i]), 1), round(float(D22[i]), 1)]))
        print(rows[-1], flush=True)
    valid = [r for r in rows if r["nodes"] > 0]
    hit = [r for r in valid if r["as_low"]]
    res = "PASS" if not hit else "FAIL" if len(hit) * 100 > len(valid) else "UNCLEAR"
    out = dict(result=res, files=len(files), scans_dropped=dropped, passes=len(t), windows=len(valid), windows_without_nodes=len(rows) - len(valid), nodes_times_windows=sum(r["nodes"] for r in valid), windows_with_such_a_node=len(hit), limit_K=LIMIT, rows=rows)
    (ROOT / "results/test6.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(ROOT / "results/scams_net_long.npz", t=t, night=night, v31=v31.astype("f4"), v22=v22.astype("f4"))
    print({k: v for k, v in out.items() if k != "rows"})


if __name__ == "__main__":
    main()
