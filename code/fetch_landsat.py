"""Download bands 5 and 7 of all fairly clear Landsat 1 to 3 pictures of path 133, row 36, 1973 to 1983 (USGS Collection 2 Level 1, from Microsoft Planetary Computer)."""
import concurrent.futures as cf
import json
import os
import urllib.request

from scams import ROOT

API = "https://planetarycomputer.microsoft.com/api/"
UA = {"User-Agent": "research-script/1.0"}
OUT = ROOT / "data/external/landsat"


def get(url, body=None):
    r = urllib.request.Request(url, data=body and json.dumps(body).encode(), headers={**UA, "Content-Type": "application/json"})
    return urllib.request.urlopen(r, timeout=300).read()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    found = {}
    for y in range(1972, 1984):
        for a, b in (("01-01", "06-30"), ("07-01", "12-31")):
            q = dict(collections=["landsat-c2-l1"], bbox=[114.1, 33.65, 114.4, 33.9], datetime=f"{y}-{a}T00:00:00Z/{y}-{b}T23:59:59Z", limit=250)
            for f in json.loads(get(API + "stac/v1/search", q))["features"]:
                if "_133036_" in f["id"] and f["properties"]["eo:cloud_cover"] <= 20:
                    found[f["id"]] = f
    token = json.loads(get(API + "sas/v1/token/landsat-c2-l1"))["token"]
    jobs = []
    for f in found.values():
        for k in ("red", "nir09", "mtl.txt"):
            if k in f["assets"]:
                u = f["assets"][k]["href"]
                if not (OUT / os.path.basename(u)).exists():
                    jobs.append(u)
    print(len(found), "pictures,", len(jobs), "files to fetch", flush=True)

    def job(u):
        p = OUT / os.path.basename(u)
        t = p.with_suffix(p.suffix + ".part")
        t.write_bytes(get(u + "?" + token))
        t.replace(p)

    with cf.ThreadPoolExecutor(8) as ex:
        list(ex.map(job, jobs))
    (ROOT / "data/manifest/landsat_133036.txt").write_text("".join(f"{i} {found[i]['properties']['eo:cloud_cover']}\n" for i in sorted(found, key=lambda i: i.split("_")[3])))
    print("done", flush=True)


if __name__ == "__main__":
    main()
