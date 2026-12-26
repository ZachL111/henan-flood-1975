"""Lines up a Landsat picture with a reference picture: shifts of tiles from the phase correlation of bands 5 and 7, then a plane through the shifts."""
import numpy as np
from scipy import ndimage as ndi

SIZE, STEP, REACH, PEAK = 768, 384, 150, 10.0


def detail(x):
    return np.where(np.isfinite(x), x - ndi.uniform_filter(np.nan_to_num(x, nan=float(np.nanmedian(x))), 31), 0).astype("f4")


def tiles(ref, pic, SIZE=SIZE, STEP=STEP, REACH=REACH):
    """(row, column, shift down, shift right, height of the peak) for each tile that both pictures cover."""
    R, P = [detail(x) for x in ref], [detail(x) for x in pic]
    h, out = SIZE // 2, []
    ro, co = np.isfinite(ref[0]), np.isfinite(pic[0])
    for i in range(0, ref[0].shape[0] - SIZE + 1, STEP):
        for j in range(0, ref[0].shape[1] - SIZE + 1, STEP):
            s = np.s_[i:i + SIZE, j:j + SIZE]
            if min(ro[s].mean(), co[s].mean()) < 0.8:
                continue
            c = 0
            for a, b in zip(R, P):
                x, y = (np.clip(p[s], *np.percentile(p[s], (2, 98))) for p in (a, b))
                f = np.fft.rfft2(x) * np.conj(np.fft.rfft2(y))
                c = c + np.fft.irfft2(f / (np.abs(f) + 1e-9), s=x.shape)
            m = np.fft.fftshift(c)[h - REACH:h + REACH + 1, h - REACH:h + REACH + 1]
            k = np.unravel_index(m.argmax(), m.shape)
            out.append((i + h, j + h, k[0] - REACH, k[1] - REACH, float(m.max() / m.std())))
    return np.array(out, float).reshape(-1, 5)


def line_up(ref, pic, others=(), **tile):
    """Returns the bands of pic (and others) in the place of ref, and a note; None if fewer than 3 tiles agree."""
    t = tiles(ref, pic, **tile)
    good = t[t[:, 4] >= PEAK]
    if len(good):
        good = good[(np.abs(good[:, 2:4] - np.median(good[:, 2:4], 0)) <= 8).all(1)]
    note = dict(tiles=len(t), used=len(good))
    if len(good) < 3:
        return None, note
    A = np.c_[np.ones(len(good)), good[:, 1] / 1000]
    fit = np.linalg.lstsq(A, good[:, 2:4], rcond=None)[0]
    left = good[:, 2:4] - A @ fit
    note.update(shift_down=round(float(np.median(good[:, 2])), 1), shift_right=round(float(np.median(good[:, 3])), 1), largest_misfit_points=round(float(np.abs(left).max()), 1), lowest_peak=round(float(good[:, 4].min()), 1))
    r, c = np.mgrid[0:ref[0].shape[0], 0:ref[0].shape[1]].astype("f4")
    down, right = (fit[0, k] + fit[1, k] * c / 1000 for k in (0, 1))
    at = [np.round(r - down), np.round(c - right)]
    return [ndi.map_coordinates(x, at, order=0, cval=np.nan) for x in list(pic) + list(others)], note
