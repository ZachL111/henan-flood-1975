"""Draws figures/lake.png and figures/microwave.png from the files in data/."""
import csv
import sys
from collections import defaultdict
from datetime import date

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scams import ROOT

sys.path.insert(0, str(ROOT))
import verify as v

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
                     "font.size": 9, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
INK, GREY, BLUE = "#173757", "#8a8984", "#2a78d6"
HALO = [pe.withStroke(linewidth=1.8, foreground="black")]
LIGHT = [pe.withStroke(linewidth=2.0, foreground="white")]


def rivers(names):
    lines = defaultdict(list)
    for r in csv.DictReader(open(ROOT / "data/rivers.csv")):
        if r["river"] in names:
            if float(r["lat"]) > 34.02 and float(r["lon"]) > 115:      # other rivers of the same names
                continue
            lines[r["river"], r["line"]].append((float(r["lon"]), float(r["lat"])))
    return [np.array(p) for p in lines.values()]


def lake():
    z = np.load(ROOT / "data/landsat_lake.npz")
    row, col = int(z["first_row"]), int(z["first_column"])
    la, lo = v.grid(z["1975-08-22_5"].shape, row, col)
    # affine fit from places to points, good to a point over this small area
    r, c = np.mgrid[0:la.shape[0]:40, 0:la.shape[1]:40]
    A = np.c_[np.ones(r.size), la[::40, ::40].ravel(), lo[::40, ::40].ravel(), la[::40, ::40].ravel() * lo[::40, ::40].ravel()]
    fit = np.linalg.lstsq(A, np.c_[r.ravel(), c.ravel()], rcond=None)[0]
    at = lambda lat, lon: np.c_[np.ones(np.size(lat)), np.ravel(lat), np.ravel(lon), np.ravel(lat) * np.ravel(lon)] @ fit
    top, left = at(34.04, 114.03)[0]
    bottom, right = at(33.57, 114.70)[0]
    fig, axes = plt.subplots(1, 3, figsize=(6.9, 1.97))
    fig.subplots_adjust(0.002, 0.01, 0.998, 0.90, 0.018)
    for ax, d, title in zip(axes, ("1975-06-29", "1975-08-22", "1975-09-09"), ("29 June 1975", "22 August 1975", "9 September 1975")):
        s = lambda b, low, high: np.clip((np.nan_to_num(v.reflectance(z[f"{d}_{b}"], d, b)) - low) / (high - low), 0, 1)
        rgb = np.dstack([s(7, 0.02, 0.40), s(5, 0.03, 0.20), s(4, 0.05, 0.20)])
        rgb[z[f"{d}_5"] == 0] = 1
        ax.imshow(rgb, interpolation="antialiased")
        ax.set(xlim=(left, right), ylim=(bottom, top), xticks=[], yticks=[])
        ax.set_title(title, fontsize=9, pad=4)
    ax = axes[1]
    for name in ("Sha", "Ying", "Qingliu"):
        for p in rivers({name}):
            q = at(p[:, 1], p[:, 0])
            ax.plot(q[:, 1], q[:, 0], color="white", lw=0.7, alpha=0.9)
    for name, la0, lo0 in (("Xihua", 33.79, 114.53), ("Zhoukou", 33.63, 114.65)):
        y, x = at(la0, lo0)[0]
        ax.plot(x, y, "o", ms=3.2, mfc="white", mec="black", mew=0.5)
        ax.text(x - 22, y - 22, name, color="white", fontsize=8, ha="right" if name == "Zhoukou" else "center", va="bottom", path_effects=HALO)
    for name, la0, lo0 in (("Qingliu", 33.965, 114.215), ("Ying", 33.725, 114.545), ("Sha", 33.622, 114.40)):
        y, x = at(la0, lo0)[0]
        ax.text(x, y, name, color="white", fontsize=7.5, ha="center", va="center", path_effects=HALO)
    y, x = at(33.592, 114.06)[0]
    axes[0].plot([x, x + 10000 / v.POINT], [y, y], color="black", lw=1.6)
    axes[0].text(x + 5000 / v.POINT, y - 14, "10 km", fontsize=8, ha="center", va="bottom")
    fig.savefig(ROOT / "figures/lake.png", dpi=300)


def microwave():
    z = np.load(ROOT / "data/esmr_nights.npz")
    nights = [k for k in z.files if k[0] == "1"]
    other, flood = [k for k in nights if k[:4] != "1975" and k not in v.LEFT_OUT], [k for k in nights if k[:4] == "1975"]
    mean = lambda keys: np.nanmean([z[k] for k in keys], 0)
    la, lo = z["glat"], z["glon"]
    box = (la[:, None] >= 31.9) & (la[:, None] <= 33.9) & (lo[None] >= 113.5) & (lo[None] <= 116.5)
    change = z[flood[0]] - mean(other)
    cmap = LinearSegmentedColormap.from_list("change", ["#0d366b", "#2a78d6", "#9ec5f4", "#f0efec", "#f3a9a7", "#e34948", "#8f1f1f"])
    cmap.set_bad("white")
    fig, (ax, side) = plt.subplots(1, 2, figsize=(6.9, 3.25), gridspec_kw=dict(width_ratios=(1.42, 1)))
    fig.subplots_adjust(0.06, 0.13, 0.985, 0.90, 0.36)
    m = ax.pcolormesh(lo, la, np.ma.masked_invalid(change), cmap=cmap, vmin=-36, vmax=36, shading="nearest", edgecolors="white", linewidth=0.3)
    for p in rivers({"Sha", "Ying", "Hong", "Ru", "Huai"}):
        ax.plot(p[:, 0], p[:, 1], color=INK, lw=0.6)
    two = np.load(ROOT / "data/landsat_lake.npz")
    lat, lon = v.grid(two["1975-08-22_5"].shape, int(two["first_row"]), int(two["first_column"]))
    c, w = v.clear_and_water(*(v.reflectance(two[f"1975-08-22_{b}"], "1975-08-22", b) for b in (5, 7)))
    ax.contour(lon[::6, ::6], lat[::6, ::6], v.ndimage.uniform_filter(w.astype(float), 25)[::6, ::6], [0.5], colors="black", linewidths=1.3)
    ax.plot(113.626, 32.983, "^", ms=5.5, mfc="white", mec="black", mew=0.8)
    ax.annotate("Banqiao dam", (113.626, 32.983), (113.0, 32.70), fontsize=8, ha="center", path_effects=LIGHT)
    ax.annotate("lake in Figure 1", (114.24, 33.93), (113.55, 34.62), fontsize=8, ha="center", arrowprops=dict(arrowstyle="-", lw=0.6), path_effects=LIGHT)
    for name, x, y in (("Huai", 115.05, 32.27), ("Hong and Ru", 114.42, 32.86), ("Sha and Ying", 115.55, 33.46)):
        ax.text(x, y, name, fontsize=7.5, color=INK, ha="center", path_effects=LIGHT)
    ax.set(xlim=(112.4, 117.1), ylim=(31.4, 35.1), aspect=1 / np.cos(np.radians(33)), xticks=range(113, 118), yticks=range(32, 36))
    ax.set_xticklabels([f"{x} E" for x in range(113, 118)])
    ax.set_yticklabels([f"{y} N" for y in range(32, 36)])
    ax.tick_params(labelsize=8, length=2.5)
    ax.set_title("Change on the night of 22 August 1975", fontsize=9, pad=5)
    bar = fig.colorbar(m, ax=ax, fraction=0.042, pad=0.025, ticks=(-30, -15, 0, 15, 30))
    bar.ax.tick_params(labelsize=8, length=2.5)
    bar.ax.set_title("K", fontsize=8, pad=4)
    bar.outline.set_linewidth(0.5)

    when = lambda k: date(1975, int(k[5:7]), int(k[7:9])).timetuple().tm_yday
    a = [np.nanmean((z[k] - mean([q for q in other if q != k]))[box]) for k in other]
    b = [np.nanmean((z[k] - mean(other))[box]) for k in flood]
    side.axhline(0, color="#c9c8c2", lw=0.6)
    for year, marker in (("1973", "s"), ("1974", "o")):
        i = [n for n, k in enumerate(other) if k[:4] == year]
        side.plot([when(other[n]) for n in i], [a[n] for n in i], marker, ms=4.6, mfc="white", mec=GREY, mew=1.0)
    side.plot([when(k) for k in flood], b, "o", ms=6, color=BLUE)
    side.text(233, -19.6, "1975", fontsize=9, ha="center")
    side.text(250.5, 9.6, "1974 (circles), 1973 (square)", fontsize=8.5, ha="right")
    side.set(ylim=(-21, 12), xlim=(219, 251), yticks=(-20, -10, 0, 10))
    side.set_xticks([date(1975, m_, d).timetuple().tm_yday for m_, d in ((8, 10), (8, 20), (8, 30))])
    side.set_xticklabels(["10 Aug", "20 Aug", "30 Aug"])
    side.set_ylabel("mean change in the box, K", fontsize=8.5, labelpad=2)
    side.tick_params(labelsize=8, length=2.5)
    side.spines[["top", "right"]].set_visible(False)
    side.set_title("All usable nights", fontsize=9, pad=5)
    fig.savefig(ROOT / "figures/microwave.png", dpi=300)


if __name__ == "__main__":
    lake()
    microwave()
