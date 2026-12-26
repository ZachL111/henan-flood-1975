#!/usr/bin/env python3
"""Recompute the numbers of the Banqiao 1975 package from the raw-record extracts.
Needs Python 3.8+ and numpy. Usage: python reproduce_banqiao.py [--data DIR] [--out DIR] [--compare numbers.json]
Record layouts (all values big-endian 16-bit integers):
 SCAMS (1400 bytes per scan, 13 spots): word 0 day of year, 1 minute of day, 2 second; arrays of 13 values, integer = value x 32,
   at byte 568 latitude, 594 longitude (deg E), 620 brightness temperature 22.235 GHz, 646 brightness temperature 31.65 GHz.
 ESMR (560 bytes per scan, 78 beams): word 1 day of year, 2 hour, 3 minute, 4 second; integer = value x 10:
   words 46-123 latitude, 124-201 longitude, 202-279 brightness temperature (19.35 GHz).
Outputs with --out: numbers.json, scams_series.csv, esmr_boxes.csv, scams_composites.npz, esmr_grids.npz."""
import argparse, csv, glob, json, os, sys, datetime
import numpy as np

def dist(la1, lo1, la2, lo2):
    p = np.pi/180; a = np.sin((la2-la1)*p/2)**2 + np.cos(la1*p)*np.cos(la2*p)*np.sin((lo2-lo1)*p/2)**2
    return 2*6371*np.arcsin(np.sqrt(a))

def load_scams(data):
    names = [r[0] for r in csv.reader(open(os.path.join(data, 'scams_region_index.csv')))][1:]
    a = np.frombuffer(open(os.path.join(data, 'scams_region_records.bin'), 'rb').read(), dtype='>i2').reshape(-1, 700)
    assert len(a) == len(names)
    files = sorted(set(names)); fi = np.array([files.index(n) for n in names])
    lat = a[:, 284:297]/32.0; lon = a[:, 297:310]/32.0; lon = np.where(lon < 0, lon + 360, lon)
    tb1 = a[:, 310:323]/32.0; tb2 = a[:, 323:336]/32.0; day = a[:, 0].astype(int); t = a[:, 1]/60.0 + a[:, 2]/3600.0
    m = (lat > 24) & (lat < 42) & (lon > 104) & (lon < 126) & (tb2 > 100) & (tb2 < 330) & (day[:, None] > 150) & (day[:, None] < 260)
    r, p = np.where(m)
    return dict(fidx=fi[r], day=day[r], t=t[r], pos=p, lat=lat[r, p], lon=lon[r, p], tb1=tb1[r, p], tb2=tb2[r, p]), len(files), len(a)

def pass_ids(S):
    pid = np.zeros(S['lat'].size, int); k = 0
    for fi in np.unique(S['fidx']):
        idx = np.where(S['fidx'] == fi)[0]; o = idx[np.argsort(S['t'][idx], kind='stable')]; pid[o[0]] = k
        for a, b in zip(o[:-1], o[1:]):
            if S['t'][b] - S['t'][a] > 0.3: k += 1
            pid[b] = k
        k += 1
    return pid

def anomalies(S, pid, ok, latmin, C0=(33.0, 114.6)):
    land = (S['lon'] > 108) & (S['lon'] < 118.5) & (S['lat'] > latmin) & (S['lat'] < 38.5)
    dC0 = dist(C0[0], C0[1], S['lat'], S['lon'])
    an1 = np.full(ok.size, np.nan); an2 = np.full(ok.size, np.nan)
    for p in np.unique(pid):
        m = (pid == p) & ok; bg = m & land & (dC0 > 250)
        if bg.sum() < 6: continue
        an1[m] = S['tb1'][m] - np.median(S['tb1'][bg]); an2[m] = S['tb2'][m] - np.median(S['tb2'][bg])
    return an1, an2, land

GLAT = np.arange(38.0, 28.0 - 1e-9, -0.25); GLON = np.arange(109.0, 120.0 + 1e-9, 0.25)
def composite(S, mask, an, sig=75.0):
    out = np.full((GLAT.size, GLON.size), np.nan); la, lo, v = S['lat'][mask], S['lon'][mask], an[mask]
    for i, y in enumerate(GLAT):
        for j, x in enumerate(GLON):
            d = dist(y, x, la, lo); w = np.exp(-0.5*(d/sig)**2); w[d > 220] = 0
            if w.sum() > 1.5: out[i, j] = (w*v).sum()/w.sum()
    return out

def footprint_sigma(pos):
    Re, h = 6371.0, 1100.0; th = np.abs((pos - 6)*7.2)*np.pi/180
    inc = np.arcsin(np.clip((Re + h)/Re*np.sin(th), 0, 1)); gam = inc - th
    sl = np.where(th > 1e-6, Re*np.sin(gam)/np.maximum(np.sin(th), 1e-9), h)
    return np.sqrt((145.0*sl/h)*(145.0*sl/(h*np.cos(inc))))/2.355

def scams_analysis(data, variant_latmin=29.0):
    S, nfiles, nrec = load_scams(data)
    ok = (S['tb1'] > 150) & (S['tb1'] < 320) & (S['tb2'] > 150) & (S['tb2'] < 320)
    pid = pass_ids(S); doyf = S['day'] + S['t']/24.0
    N = dict(scams_files=nfiles, scams_records=int(nrec), scams_spots=int(ok.size), scams_spots_kept=int(ok.sum()))
    # step 1: anomalies for the static pattern and the sea-land contrast (background over 29-38.5 N unless the variant says otherwise)
    a1, a2, _ = anomalies(S, pid, ok, variant_latmin); useA = np.isfinite(a2)
    prem = useA & (doyf >= 206) & (doyf < 219)
    pre2 = composite(S, prem, a2); pre1 = composite(S, prem, a1)
    comp = {'pre': pre2}
    for name, (a, b) in (('peak', (221, 230)), ('late', (230, 238))): comp[name] = composite(S, useA & (doyf >= a) & (doyf < b), a2)
    d = comp['peak'] - pre2; i, j = np.unravel_index(np.nanargmin(d), d.shape)
    N['composite_peak_minus_pre'] = dict(min_K=float(d[i, j]), lat=float(GLAT[i]), lon=float(GLON[j]))
    sea = useA & (S['lon'] > 122.5) & (S['lon'] < 126) & (S['lat'] > 27) & (S['lat'] < 34)
    DT2 = round(float(np.median(a2[sea])), 1); DT1 = round(float(np.median(a1[sea])), 1)
    N['sea_minus_land'] = dict(K_31GHz=DT2, K_22GHz=DT1, n=int(sea.sum()), p10_31=float(np.percentile(a2[sea], 10)), p90_31=float(np.percentile(a2[sea], 90)))
    # step 2: anomalies for the fit (background over 28.5-38.5 N), minus the static pattern
    b1, b2, land = anomalies(S, pid, ok, 28.5)
    gi = np.clip(np.round((GLAT[0] - S['lat'])/0.25).astype(int), 0, GLAT.size-1); gj = np.clip(np.round((S['lon'] - GLON[0])/0.25).astype(int), 0, GLON.size-1)
    c2 = b2 - pre2[gi, gj]; c1 = b1 - pre1[gi, gj]; use = np.isfinite(c2) & land
    sig = footprint_sigma(S['pos'])
    s2 = float(np.nanstd(c2[use & (doyf < 219)])); s1 = float(np.nanstd(c1[use & (doyf < 219)])); N['spot_noise_K'] = dict(K_31GHz=s2, K_22GHz=s1)
    def mf(L, m, c, DT):
        dd = dist(L[0], L[1], S['lat'][m], S['lon'][m]); g = np.exp(-0.5*(dd/sig[m])**2)/(2*np.pi*sig[m]**2); g[dd > 450] = 0; gg = float((g*g).sum())
        return (float((g*c[m]).sum()/(DT*gg)), gg) if gg > 0 else (float('nan'), 0.0)
    LAS = np.arange(36.0, 30.0 - 1e-9, -0.25); LOS = np.arange(111.0, 118.0 + 1e-9, 0.25)
    def scan(m):
        best = (None, None, float('nan'), -1e9)
        for y in LAS:
            for x in LOS:
                A, gg = mf((y, x), m, c2, DT2)
                if gg <= 0: continue
                snr = A*abs(DT2)*np.sqrt(gg)/s2
                if snr > best[3]: best = (float(y), float(x), A, float(snr))
        return dict(lat=best[0], lon=best[1], area_km2=best[2], snr=best[3], passes=int(len(np.unique(pid[m]))))
    N['best_fit'] = {k: scan(use & (doyf >= a) & (doyf < b)) for k, (a, b) in (('pre_25Jul_6Aug', (206, 219)), ('peak_9_17Aug', (221, 230)), ('late_18_25Aug', (230, 237.9)), ('post_28Aug_2Sep', (240, 246)))}
    N['windows'] = {lab: scan(use & (doyf >= a) & (doyf < b)) for a, b, lab in ((221, 224, '9-11 Aug'), (224, 227, '12-14 Aug'), (227, 230, '15-17 Aug'), (230, 233, '18-20 Aug'), (233, 236, '21-23 Aug'), (236, 239, '24-26 Aug'), (239, 242, '27-29 Aug'))}
    N['null_windows'] = {lab: scan(use & (doyf >= a) & (doyf < b)) for a, b, lab in ((206, 209, '25-27 Jul'), (209, 212, '28-30 Jul'), (212, 215, '31 Jul-2 Aug'), (215, 218.9, '3-6 Aug'))}
    pk = use & (doyf >= 221) & (doyf < 230)
    N['day_night_9_17Aug'] = dict(day=scan(pk & (S['t'] < 6)), night=scan(pk & (S['t'] > 14)))
    L = (N['best_fit']['peak_9_17Aug']['lat'], N['best_fit']['peak_9_17Aug']['lon'])
    def series(L):
        rows = []
        for p in np.unique(pid):
            m = (pid == p) & use
            if m.sum() < 5: continue
            A2, g2 = mf(L, m, c2, DT2); A1, g1 = mf(L, m, c1, DT1)
            if not np.isfinite(A2) or g2 <= 0: continue
            rows.append((float(doyf[m].mean()), A2, s2/(abs(DT2)*np.sqrt(g2)), A1, s1/(abs(DT1)*np.sqrt(g1))))
        R = np.array(rows); return R[np.argsort(R[:, 0])]
    R = series(L); N['passes_fitted'] = int(len(R)); R = R[R[:, 2] < 2500]; N['passes_kept'] = int(len(R))
    PER = (('25 Jul-6 Aug', 206, 219), ('9-17 Aug', 221, 230), ('18-25 Aug', 230, 238), ('28 Aug-2 Sep', 240, 246))
    def pm(R, a, b):
        s = R[(R[:, 0] >= a) & (R[:, 0] < b)]
        return dict(mean_km2=float(s[:, 1].mean()), sd_km2=float(s[:, 1].std(ddof=1)) if len(s) > 1 else float('nan'), n=int(len(s)), mean_km2_22GHz=float(s[:, 3].mean()))
    N['flood_point'] = dict(lat=L[0], lon=L[1], periods={lab: pm(R, a, b) for lab, a, b in PER})
    k = int(np.argmax(R[:, 1])); N['largest_pass'] = dict(area_km2=float(R[k, 1]), time_utc=(datetime.datetime(1975, 1, 1) + datetime.timedelta(days=R[k, 0] - 1)).strftime('%Y-%m-%d %H:%M'))
    N['series'] = [[(datetime.datetime(1975, 1, 1) + datetime.timedelta(days=r[0] - 1)).strftime('%Y-%m-%d %H:%M')] + [float(x) for x in r] for r in R]
    CT = {'north plain 35.9N 115.0E': (35.9, 115.0), 'Shandong 36.3N 117.0E': (36.3, 117.0), 'Hebei 37.6N 115.0E': (37.6, 115.0), 'west 34.2N 110.0E': (34.2, 110.0), 'southwest 31.5N 111.5E': (31.5, 111.5), 'Jianghan 30.5N 113.0E': (30.5, 113.0)}
    N['controls'] = {}
    for name, Lc in CT.items():
        Rc = series(Lc); Rc = Rc[Rc[:, 2] < 2500]; N['controls'][name] = {lab: {k2: v for k2, v in pm(Rc, a, b).items() if k2 != 'mean_km2_22GHz'} for lab, a, b in PER}
    return N, comp

def esmr_analysis(data):
    names = [r[0] for r in csv.reader(open(os.path.join(data, 'esmr_region_index.csv')))][1:]
    a = np.frombuffer(open(os.path.join(data, 'esmr_region_records.bin'), 'rb').read(), dtype='>i2').reshape(-1, 280); names = np.array(names)
    boxes = {'F': (32.5, 33.7, 114.0, 115.3), 'N': (34.3, 35.3, 113.8, 115.6), 'W': (32.5, 33.7, 112.0, 113.2), 'E': (32.3, 33.3, 115.6, 117.2), 'S': (31.3, 32.1, 113.6, 115.2)}
    out = []
    for f in sorted(set(names)):
        r = a[names == f]; lat = r[:, 46:124]/10.0; lon = r[:, 124:202]/10.0; lon = np.where(lon < 0, lon + 360, lon); tb = r[:, 202:280]/10.0; t = r[:, 2] + r[:, 3]/60.0 + r[:, 4]/3600.0
        good = (tb > 100) & (tb < 320); row = dict(file=f, doy=int(r[0, 1]))
        for k, (la0, la1, lo0, lo1) in boxes.items():
            m = good & (lat >= la0) & (lat <= la1) & (lon >= lo0) & (lon <= lo1)
            row['Tb_' + k] = float(tb[m].mean()) if m.sum() >= 3 else None
            if k == 'F':
                row['n_F'] = int(m.sum())
                if m.any():
                    bb = np.where(m.any(axis=0))[0]; row['beams_F'] = [int(bb[0]), int(bb[-1])]; row['hour_utc'] = float(t[np.where(m.any(axis=1))[0]].mean())
        row['F_minus_N'] = (row['Tb_F'] - row['Tb_N']) if (row['Tb_F'] is not None and row['Tb_N'] is not None) else None
        out.append(row)
    return out

EGLAT = np.arange(36.0, 31.0 - 1e-9, -0.25); EGLON = np.arange(112.0, 118.5 + 1e-9, 0.25)
LAKES = {'Hongze': (33.30, 118.60), 'Taihu': (31.23, 120.13), 'Chaohu': (31.55, 117.55), 'Gaoyou': (32.85, 119.30)}
EBOXES = {'flood_zone_31.9-33.9N_113.5-116.5E': (31.9, 33.9, 113.5, 116.5), 'paddy_belt_31.0-31.9N_113.5-116.5E': (31.0, 31.9, 113.5, 116.5)}

def esmr_maps(data):
    """Maps of ESMR 19.35 GHz brightness temperature minus the median of the same beam position (+-2 beams) over the plain at
    34.2-35.4 N, 112.5-117.5 E in the same pass, gridded at 0.25 deg (Gaussian weights, sigma 12 km, cut at 30 km).
    Also: where four known lakes appear (a check of the stored latitudes and longitudes), and the change of each night
    pass against the mean of the late-May and 1 June night passes (leave-one-out for those passes themselves)."""
    names = np.array([r[0] for r in csv.reader(open(os.path.join(data, 'esmr_region_index.csv')))][1:])
    a = np.frombuffer(open(os.path.join(data, 'esmr_region_records.bin'), 'rb').read(), dtype='>i2').reshape(-1, 280)
    P = {}; grids = {}; offs = {'day': [], 'night': []}
    for f in sorted(set(names)):
        key = f.split('_')[1]; r = a[names == f]
        lat = r[:, 46:124]/10.0; lon = r[:, 124:202]/10.0; lon = np.where(lon < 0, lon + 360, lon); tb = r[:, 202:280]/10.0
        hour = r[:, 2] + r[:, 3]/60.0 + r[:, 4]/3600.0; good = (tb > 100) & (tb < 320); night = bool(hour.mean() > 9)
        for la0, lo0 in LAKES.values():
            m = good & (np.abs(lat - la0) < 0.9) & (np.abs(lon - lo0) < 0.9/np.cos(np.radians(la0)))
            if m.sum() < 25: continue
            bg = np.percentile(tb[m], 85); w = np.clip(bg - tb[m] - 10, 0, None)
            if (w > 0).sum() < 3 or bg - tb[m].min() <= 25: continue
            offs['night' if night else 'day'].append([float(((w*lat[m]).sum()/w.sum() - la0)*111.2), float(((w*lon[m]).sum()/w.sum() - lo0)*111.2*np.cos(np.radians(la0)))])
        refm = good & (lat >= 34.2) & (lat <= 35.4) & (lon >= 112.5) & (lon <= 117.5); ref = np.full(78, np.nan)
        for b in range(78):
            lo, hi = max(0, b - 2), min(78, b + 3); v = tb[:, lo:hi][refm[:, lo:hi]]
            if v.size >= 5: ref[b] = np.median(v)
        an = tb - ref[None, :]; fin = good & np.isfinite(an)
        zone = fin & (lat >= 32.2) & (lat <= 33.7) & (lon >= 113.6) & (lon <= 115.6)
        if zone.sum() < 10: continue
        z = an[zone]; ki, kj = np.unravel_index(np.argmin(np.where(zone, an, 1e9)), an.shape); bb = np.where(zone.any(axis=0))[0]
        sea = good & (lat >= 27) & (lat <= 34) & (lon >= 122.5) & (lon <= 126)
        land = fin & (lat > 31) & (lat < 36) & (lon > 112) & (lon < 118.5); land_sd = float(np.std(tb[land]))
        P[key] = dict(hour_utc=float(hour[zone.any(axis=1)].mean()), night=night, flat=bool(land_sd < 3.0), land_sd_K=land_sd, beams=[int(bb[0]), int(bb[-1])], n=int(zone.sum()),
                      min_K=float(z.min()), p5_K=float(np.percentile(z, 5)), p25_K=float(np.percentile(z, 25)), median_K=float(np.median(z)),
                      n_below_20=int((z < -20).sum()), n_below_30=int((z < -30).sum()), n_below_40=int((z < -40).sum()), min_at=[float(lat[ki, kj]), float(lon[ki, kj])],
                      land_reference_K=float(np.nanmedian(ref)), sea_minus_land_K=(float(np.median(tb[sea]) - np.nanmedian(ref)) if sea.sum() >= 10 else None))
        m = fin & (lat > 30.5) & (lat < 36.5) & (lon > 111.5) & (lon < 119); la, lo_, v = lat[m], lon[m], an[m]
        g = np.full((EGLAT.size, EGLON.size), np.nan)
        for i, y in enumerate(EGLAT):
            for j, x in enumerate(EGLON):
                d = dist(y, x, la, lo_); w = np.exp(-0.5*(d/12.0)**2); w[d > 30] = 0
                if w.sum() > 0.5: g[i, j] = (w*v).sum()/w.sum()
        grids['g_' + key] = g
    out = {'passes': P, 'lake_offsets_km': {}, 'change_vs_late_May_nights': {}}
    for k, v in offs.items():
        arr = np.array(v); out['lake_offsets_km'][k] = dict(n=int(len(arr)), north_median=float(np.median(arr[:, 0])), north_q25=float(np.percentile(arr[:, 0], 25)), north_q75=float(np.percentile(arr[:, 0], 75)), east_median=float(np.median(arr[:, 1])), east_q25=float(np.percentile(arr[:, 1], 25)), east_q75=float(np.percentile(arr[:, 1], 75)))
    nights = [k for k in sorted(P) if P[k]['night'] and not P[k]['flat']]; basekeys = [k for k in nights if k[5:7] in ('05', '06')]
    out['baseline_passes'] = basekeys
    cell = (0.25*111.2)*(0.25*111.2*np.cos(np.radians(EGLAT)))[:, None]*np.ones((1, EGLON.size))
    for k in nights:
        st = np.stack([grids['g_' + b] for b in basekeys if b != k]); c = np.isfinite(st).sum(axis=0)
        base = np.where(c > 0, np.nansum(st, axis=0)/np.maximum(c, 1), np.nan); d = grids['g_' + k] - base; row = {}
        for bn, (la0, la1, lo0, lo1) in EBOXES.items():
            zm = (EGLAT[:, None] >= la0) & (EGLAT[:, None] <= la1) & (EGLON[None, :] >= lo0) & (EGLON[None, :] <= lo1); ok = zm & np.isfinite(d)
            row[bn] = dict(cells=int(ok.sum()), cells_in_box=int(zm.sum()), mean_K=float(d[ok].mean()), min_K=float(d[ok].min()), cells_below_minus15=int((d[ok] < -15).sum()), km2_below_minus15=float(cell[ok & (d < -15)].sum()),
                           open_water_equiv_km2_if_100K=float((-d[ok]*cell[ok]).sum()/100.0), open_water_equiv_km2_if_130K=float((-d[ok]*cell[ok]).sum()/130.0))
        out['change_vs_late_May_nights'][k] = row
    return out, grids

def largest_patch(m):
    """Number of cells in the largest 4-connected group of True cells."""
    m = m.copy(); best = 0; H, W = m.shape
    for i, j in zip(*np.nonzero(m)):
        if not m[i, j]: continue
        stack = [(i, j)]; m[i, j] = False; n = 0
        while stack:
            y, x = stack.pop(); n += 1
            for yy, xx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
                if 0 <= yy < H and 0 <= xx < W and m[yy, xx]: m[yy, xx] = False; stack.append((yy, xx))
        best = max(best, n)
    return best

def landsat_reservoir(data):
    """Largest connected dark patch in Landsat MSS band 7 (60 m pixels) inside a 20.4 km square window that ends 4.8 km east of the
    Banqiao dam (UTM zone 49: 744840 E, 3652118 N), for three thresholds given as a fraction of the window's median value.
    Needs Pillow to read the PNG crops; returns None without it."""
    try:
        from PIL import Image
    except Exception:
        return None
    col0 = int((744840 - 728370)/60.0); row0 = int((3677910 - 3652118)/60.0); out = {}
    for p in sorted(glob.glob(os.path.join(data, 'landsat_crops', 'c_*_B7.png'))):
        a = np.array(Image.open(p)); a = a[..., 0] if a.ndim == 3 else a
        w = a[max(row0 - 170, 0):row0 + 170, max(col0 - 260, 0):col0 + 80].astype(float); med = float(np.median(w[w > 0])); row = {'window_median': med}
        for frac in (0.35, 0.45, 0.55): row['km2_below_%.2f_of_median' % frac] = float(largest_patch((w > 0) & (w < frac*med))*0.0036)
        out[os.path.basename(p)[2:10]] = row
    return out

def compare(a, b, path='', tol=1e-6, bad=None):
    bad = [] if bad is None else bad
    if isinstance(a, dict):
        for k in a:
            if k not in b: bad.append(path + '/' + k + ' missing')
            else: compare(a[k], b[k], path + '/' + str(k), tol, bad)
    elif isinstance(a, list):
        if len(a) != len(b): bad.append(path + ' length')
        else:
            for i, (x, y) in enumerate(zip(a, b)): compare(x, y, path + '[%d]' % i, tol, bad)
    elif isinstance(a, float) or isinstance(b, float):
        if a is None or b is None or not (abs(a - b) <= tol*max(1.0, abs(a), abs(b)) or (a != a and b != b)): bad.append('%s: %r vs %r' % (path, a, b))
    elif a != b: bad.append('%s: %r vs %r' % (path, a, b))
    return bad

def main():
    ap = argparse.ArgumentParser(); here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument('--data', default=os.path.join(here, '..', 'data')); ap.add_argument('--out', default=None); ap.add_argument('--compare', default=None)
    a = ap.parse_args()
    N, comp = scams_analysis(a.data); N['esmr'] = esmr_analysis(a.data)
    N['esmr_maps'], egrids = esmr_maps(a.data)
    LS = landsat_reservoir(a.data)
    if LS is None: print('Pillow is not installed: the Landsat reservoir areas are skipped')
    else:
        N['landsat'] = LS
        for k, v in LS.items(): print('Landsat band 7 %s: largest dark patch %.1f km2 (threshold 0.45 of median; %.1f and %.1f km2 at 0.35 and 0.55)' % (k, v['km2_below_0.45_of_median'], v['km2_below_0.35_of_median'], v['km2_below_0.55_of_median']))
    Nv, _ = scams_analysis(a.data, variant_latmin=28.5)
    N['variant_same_background_for_pattern_and_fit'] = dict(peak_mean_km2=Nv['flood_point']['periods']['9-17 Aug']['mean_km2'], pre_mean_km2=Nv['flood_point']['periods']['25 Jul-6 Aug']['mean_km2'], best_fit_peak=Nv['best_fit']['peak_9_17Aug'])
    fp = N['flood_point']; print('SCAMS: %d files, %d records, %d spots (%d kept)' % (N['scams_files'], N['scams_records'], N['scams_spots'], N['scams_spots_kept']))
    print('sea minus land: %.1f K (31.65 GHz), %.1f K (22.235 GHz)' % (N['sea_minus_land']['K_31GHz'], N['sea_minus_land']['K_22GHz']))
    for k, v in N['best_fit'].items(): print('best fit %-16s %.2fN %.2fE  %6.0f km2  SNR %.1f' % (k, v['lat'], v['lon'], v['area_km2'], v['snr']))
    for k, v in N['windows'].items(): print('window %-10s %.2fN %.2fE  %6.0f km2  SNR %.1f' % (k, v['lat'], v['lon'], v['area_km2'], v['snr']))
    for k, v in fp['periods'].items(): print('flood point %.2fN %.2fE, %-12s mean %6.0f km2 (SD %5.0f, n=%d); 22 GHz %6.0f' % (fp['lat'], fp['lon'], k, v['mean_km2'], v['sd_km2'], v['n'], v['mean_km2_22GHz']))
    print('largest pass %.0f km2 at %s UTC; passes kept %d of %d' % (N['largest_pass']['area_km2'], N['largest_pass']['time_utc'], N['passes_kept'], N['passes_fitted']))
    for r in N['esmr']:
        if r.get('n_F'): print('ESMR %s  %5.2f h  F-N %s' % (r['file'][13:24], r['hour_utc'], ('%+.1f K' % r['F_minus_N']) if r['F_minus_N'] is not None else 'n/a'))
    EM = N['esmr_maps']; lo = EM['lake_offsets_km']
    for k in ('night', 'day'): print('ESMR lakes, %s passes: n=%d, median offset %+.0f km north (quartiles %+.0f, %+.0f), %+.0f km east (quartiles %+.0f, %+.0f)' % (k, lo[k]['n'], lo[k]['north_median'], lo[k]['north_q25'], lo[k]['north_q75'], lo[k]['east_median'], lo[k]['east_q25'], lo[k]['east_q75']))
    for k, v in EM['passes'].items(): print('ESMR zone %s %5.2f h %s beams %2d-%2d n=%3d  min %6.1f p25 %6.1f median %6.1f K  below -20/-30/-40 K: %2d/%2d/%2d  land SD %.1f K%s' % (k, v['hour_utc'], 'night' if v['night'] else 'day  ', v['beams'][0], v['beams'][1], v['n'], v['min_K'], v['p25_K'], v['median_K'], v['n_below_20'], v['n_below_30'], v['n_below_40'], v['land_sd_K'], '  FLAT, not used' if v['flat'] else ''))
    for k, v in EM['change_vs_late_May_nights'].items():
        fz = v['flood_zone_31.9-33.9N_113.5-116.5E']; pb = v['paddy_belt_31.0-31.9N_113.5-116.5E']
        print('ESMR change %s  flood zone: cells %3d/%d mean %+5.1f K min %+5.1f K, below -15 K %5.0f km2, water-equivalent %5.0f km2 (100 K) %5.0f km2 (130 K) | paddy belt mean %+5.1f K' % (k, fz['cells'], fz['cells_in_box'], fz['mean_K'], fz['min_K'], fz['km2_below_minus15'], fz['open_water_equiv_km2_if_100K'], fz['open_water_equiv_km2_if_130K'], pb['mean_K']))
    if a.out:
        os.makedirs(a.out, exist_ok=True); json.dump(N, open(os.path.join(a.out, 'numbers.json'), 'w'), indent=1)
        with open(os.path.join(a.out, 'scams_series.csv'), 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['time_utc', 'day_of_year_utc', 'open_water_km2_31.65GHz', 'noise_1sd_km2', 'open_water_km2_22.235GHz', 'noise_1sd_km2_22GHz']); w.writerows(N['series'])
        with open(os.path.join(a.out, 'esmr_boxes.csv'), 'w', newline='') as fh:
            keys = ['file', 'doy', 'hour_utc', 'beams_F', 'n_F', 'Tb_F', 'Tb_N', 'Tb_W', 'Tb_E', 'Tb_S', 'F_minus_N']; w = csv.writer(fh); w.writerow(keys)
            for r in N['esmr']: w.writerow([r.get(k) for k in keys])
        np.savez(os.path.join(a.out, 'scams_composites.npz'), glat=GLAT, glon=GLON, **comp)
        np.savez(os.path.join(a.out, 'esmr_grids.npz'), glat=EGLAT, glon=EGLON, **egrids)
    if a.compare:
        ref = json.load(open(a.compare)); bad = compare(json.loads(json.dumps(N)), ref)
        print('ALL VALUES MATCH' if not bad else 'DIFFERENCES:\n' + '\n'.join(bad[:40])); sys.exit(1 if bad else 0)

if __name__ == '__main__':
    main()
