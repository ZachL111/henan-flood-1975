"""Nimbus 6 SCAMS: own decoder for the raw tape files, passes, and the change on a 0.5-degree net (Test 1)."""
import glob
import json
import os
import pathlib
import struct

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW = os.environ.get("SCAMS_RAW", str(pathlib.Path.home() / "Downloads"))
FLOOD = (33.0, 114.5)
LAT, LON = np.arange(24, 42.01, 0.5), np.arange(104, 126.01, 0.5)
NLA, NLO = (a.ravel() for a in np.meshgrid(LAT, LON, indexing="ij"))
FIELDS = {"tb22": 620, "tb31": 646, "tb52": 672, "tb53": 698, "tb55": 724, "lat": 568, "lon": 594}


def km(la1, lo1, la2, lo2):
    a, b, c, d = map(np.radians, (la1, lo1, la2, lo2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2
    return 12742 * np.arcsin(np.sqrt(h))


def records(name):
    """Data bytes of the blocks of one tape file, cut into records of 1400 bytes."""
    data, pos, out = open(name, "rb").read(), 0, []
    while pos + 4 <= len(data):
        n = struct.unpack_from("<I", data, pos)[0]
        pos += 4
        if n == 0:
            continue
        if n % 1400 or n > 28000:
            raise ValueError(f"{name}: block of {n} bytes at {pos}")
        block = data[pos:pos + n]
        if pos + n + 4 > len(data):                    # the last block has no length at its end and can be shorter
            block = block[:len(block) // 1400 * 1400]
        out += [block[i:i + 1400] for i in range(0, len(block) - 1399, 1400)]
        pos += n + 4
    return out


def load(files):
    """All spots of all files: time in days of 1975 (1 January 0 h = 1.0), scan number, spot, position, brightness temperatures."""
    rows, scan = [], 0
    for name in files:
        year = int(os.path.basename(name).split("_")[1][:4])
        shift = 365 * (year - 1975)
        for r in records(name):
            w = np.frombuffer(r, ">i2")
            day, minute, second = int(w[0]), int(w[1]), int(w[2])
            if not (1 <= day <= 366 and 0 <= minute < 1440 and 0 <= second < 60) or (day, minute, second) == (0, 0, 0):
                continue
            v = {k: w[o // 2:o // 2 + 13] / 32 for k, o in FIELDS.items()}
            t = day + shift + minute / 1440 + second / 86400
            for s in range(13):
                rows.append((t, scan, s, v["lat"][s], v["lon"][s] % 360, *(v[k][s] for k in ("tb22", "tb31", "tb52", "tb53", "tb55"))))
            scan += 1
    a = np.array(rows)
    return a[np.argsort(a[:, 0], kind="stable")]


def clean(a):
    """Rules of Test 1: window channels between 150 and 320 K, no scan with odd sounding channels."""
    ok = (a[:, 5] > 150) & (a[:, 5] < 320) & (a[:, 6] > 150) & (a[:, 6] < 320)
    bad = np.zeros(int(a[:, 1].max()) + 1, bool)
    for c in (8, 9):
        usual = np.array([np.median(a[ok & (a[:, 2] == s), c]) for s in range(13)])
        off = a[:, c] - usual[a[:, 2].astype(int)]
        order = np.argsort(a[:, 1], kind="stable")
        ids, start = np.unique(a[order, 1], return_index=True)
        for i, part in zip(ids.astype(int), np.split(off[order], start[1:])):
            if abs(np.median(part)) > 15:
                bad[i] = True
    return a[ok & ~bad[a[:, 1].astype(int)]], int(bad.sum())


def net(a):
    """Value of the nearest spot within 80 km for every node and pass. Returns times, day or night, two arrays (pass, node)."""
    near = (a[:, 3] > 22.5) & (a[:, 3] < 43.5) & (a[:, 4] > 102) & (a[:, 4] < 128)
    a = a[near]
    cut = np.flatnonzero(np.diff(a[:, 0]) > 0.0105) + 1            # 15 minutes: next pass
    times, night, v31, v22 = [], [], [], []
    for p in np.split(a, cut):
        if len(p) < 40:
            continue
        d = km(NLA[:, None], NLO[:, None], p[None, :, 3], p[None, :, 4])
        i = d.argmin(1)
        good = d[np.arange(len(NLA)), i] <= 80
        t = p[:, 0].mean()
        times.append(t)
        night.append(((t % 1) * 24 + 114.5 / 15) % 24 < 6 or ((t % 1) * 24 + 114.5 / 15) % 24 > 18)
        v31.append(np.where(good, p[i, 6], np.nan))
        v22.append(np.where(good, p[i, 5], np.nan))
    return np.array(times), np.array(night), np.array(v31), np.array(v22)


def median(x, least):
    with np.errstate(all="ignore"):
        import warnings
        warnings.simplefilter("ignore")
        return np.where(np.isfinite(x).sum(0) >= least, np.nanmedian(x, 0), np.nan)


def change(t, night, v, base, far, v31=None):
    """Change against the median of the passes in base = (first day, last day + 1), day and night apart; the median of the far inland nodes is taken off."""
    ref31 = {}
    c = np.full(v.shape, np.nan)
    for n in (False, True):
        in_base = (t >= base[0]) & (t < base[1]) & (night == n)
        b = median(v[in_base], 3) if in_base.any() else np.full(v.shape[1], np.nan)
        ref31[n] = b
        c[night == n] = v[night == n] - b
    return c, ref31


def inland(ref31):
    b = np.nanmean([ref31[False], ref31[True]], 0)
    sea = b < 230
    d = km(NLA[:, None], NLO[:, None], NLA[sea][None], NLO[sea][None]).min(1)
    return (b >= 255) & (d >= 200)


def test1(t, night, v31, v22, base=(206.0, 218.0), window=(221.0, 230.0)):
    from_flood = km(NLA, NLO, *FLOOD)
    c31, ref = change(t, night, v31, base, None)
    c22, _ = change(t, night, v22, base, None)
    land = inland(ref)
    far = land & (from_flood > 400)
    for c in (c31, c22):
        c -= np.nanmedian(np.where(far, c, np.nan), 1)[:, None]
    use = (t >= window[0]) & (t < window[1])
    out = {}
    for name, c in (("31.65 GHz", c31), ("22.235 GHz", c22)):
        n = np.isfinite(c[use]).sum(0)
        D = np.where(land & (n >= 5), np.nanmean(np.where(np.isfinite(c[use]), c[use], np.nan), 0), np.nan)
        i, j = np.nanargmin(D), np.nanargmin(np.where(far, D, np.nan))
        out[name] = dict(nodes=int(np.isfinite(D).sum()), lowest_K=round(float(D[i]), 2), at=[float(NLA[i]), float(NLO[i])], passes=int(n[i]),
                         km_from_33N_114_5E=round(float(from_flood[i])), lowest_far_K=round(float(D[j]), 2), far_at=[float(NLA[j]), float(NLO[j])],
                         ratio=round(float(D[i] / D[j]), 2), at_33N_114_5E=round(float(D[(NLA == 33) & (NLO == 114.5)][0]), 2))
    return out, c31, c22, land


if __name__ == "__main__":
    files = sorted(glob.glob(RAW + "/Nimbus6-SCAMS_1975m*.TAP"))
    listed = {line.split(",")[0] for line in open(ROOT / "data/manifest/raw_file_list.csv")}
    files = [f for f in files if os.path.basename(f) in listed]
    a = load(files)
    b, dropped = clean(a)
    t, night, v31, v22 = net(b)
    r, c31, c22, land = test1(t, night, v31, v22)
    np.savez_compressed(ROOT / "results/scams_net.npz", t=t, night=night, v31=v31.astype("f4"), v22=v22.astype("f4"), c31=c31.astype("f4"), c22=c22.astype("f4"), land=land)
    ok = all(x["km_from_33N_114_5E"] <= 100 and x["ratio"] >= 1.5 for x in r.values())
    fail = any(x["km_from_33N_114_5E"] > 200 for x in r.values())
    r["result"] = "PASS" if ok else "FAIL" if fail else "UNCLEAR"
    r["files"], r["spots"], r["spots_kept"], r["scans_dropped"], r["passes_used"] = len(files), len(a), len(b), dropped, len(t)
    (ROOT / "results/test1.json").write_text(json.dumps(r, indent=1))
    print(json.dumps(r, indent=1))
