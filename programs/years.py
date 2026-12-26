"""Test 5: ESMR (Nimbus 5) nights of August 1975 against August and early September of 1973 and 1974."""
import csv
import glob
import importlib.util
import json
import os
import pathlib
import struct
import sys
import tempfile

import numpy as np

from scams import RAW, ROOT

spec = importlib.util.spec_from_file_location("package", os.environ.get("PACKAGE_PROGRAM", str(ROOT / "programs/esmr_maps.py")))
package = importlib.util.module_from_spec(spec)
spec.loader.exec_module(package)


def records(name):
    data, pos, out = open(name, "rb").read(), 0, []
    while pos + 4 <= len(data):
        n = struct.unpack_from("<I", data, pos)[0]
        pos += 4
        if n == 0:
            continue
        if n % 560 or n > 56000:
            raise ValueError(f"{name}: block of {n} bytes at {pos}")
        block = data[pos:pos + n]
        out += [block[i:i + 560] for i in range(0, len(block) - 559, 560)]
        pos += n + 4
    return out


def main():
    listed = {line.split(",")[0] for line in open(ROOT / "data/manifest/raw_file_list.csv")}
    files = [f for f in glob.glob(RAW + "/Nimbus5-ESMR_1975m*.TAP") if os.path.basename(f) in listed] + glob.glob(str(ROOT / "data/external/nasa/Nimbus5-ESMR_*.TAP"))
    files = [f for _, f in sorted({os.path.basename(f): f for f in files}.items())]
    with tempfile.TemporaryDirectory() as tmp:
        rows, blob = [["file", "record_in_file"]], []
        for f in files:
            for i, r in enumerate(records(f)):
                w = np.frombuffer(r, ">i2")
                la, lo = w[46:124] / 10, w[124:202] / 10 % 360
                if ((la >= 26) & (la <= 40) & (lo >= 106) & (lo <= 127)).any():
                    rows.append([os.path.basename(f), i])
                    blob.append(r)
        csv.writer(open(tmp + "/esmr_region_index.csv", "w", newline="")).writerows(rows)
        pathlib.Path(tmp, "esmr_region_records.bin").write_bytes(b"".join(blob))
        out, grids = package.esmr_maps(tmp)
    P = out["passes"]
    old = np.load(ROOT / "data/esmr_grids_first.npz")
    same = all(np.allclose(old[k], grids[k], equal_nan=True) for k in old.files if k.startswith("g_") and k in grids)
    print(len(files), "files", len(blob), "records; maps of the package reproduced:", same)
    la, lo = package.EGLAT, package.EGLON
    box = (la[:, None] >= 31.9) & (la[:, None] <= 33.9) & (lo[None] >= 113.5) & (lo[None] <= 116.5)
    usable = lambda k: P[k]["night"] and not P[k]["flat"] and np.isfinite(grids["g_" + k][box]).sum() >= 60
    other = [k for k in sorted(P) if k[:4] in ("1973", "1974") and usable(k)]
    flood = [k for k in sorted(P) if "1975m0820" <= k < "1975m0831" and usable(k)]
    stack = lambda ks: np.nanmean([grids["g_" + k] for k in ks], 0)
    mean = lambda k, ks: float(np.nanmean((grids["g_" + k] - stack(ks))[box]))
    o = {k: round(mean(k, [q for q in other if q != k]), 2) for k in other}
    f = {k: round(mean(k, other), 2) for k in flood}
    v, w = np.array(list(o.values())), np.array(list(f.values()))
    res = "UNCLEAR"
    if len(w) and len(v):
        res = "PASS" if w.max() < v.min() else "FAIL" if (w.mean() < v).mean() < 0.95 else "UNCLEAR"
    left = {k: dict(night=P[k]["night"], flat=P[k]["flat"], cells=int(np.isfinite(grids["g_" + k][box]).sum())) for k in sorted(P) if k not in other + flood and P[k]["night"]}
    r = dict(result=res, nights_1973_1974=o, nights_1975=f, package_maps_reproduced=bool(same), night_passes_not_used=left)
    (ROOT / "results/test5.json").write_text(json.dumps(r, indent=1))
    np.savez_compressed(ROOT / "results/esmr_years.npz", glat=la, glon=lo, **{k: grids["g_" + k].astype("f4") for k in other + flood})
    print(json.dumps(r, indent=1))


if __name__ == "__main__":
    main()
