"""Independent-instrument check with TESS FFI cutouts (MAST TESScut). For a known ZTF period:
per sector: background-subtract (20th percentile of the cutout per frame), 3x3 aperture on the target pixel, quality==0,
1-day running-median detrend, LS; report power at f0=1/P_phot and its rank against all 2/T-wide windows over 0.5-12 c/d;
per-pixel power map at f0 (localisation); folded on the ZTF ephemeris to check the phase of minimum.
Usage: python tess_check.py <ra> <dec> <P_phot> <T0_hmjd> <fits...>"""
import sys, json, numpy as np
from astropy.io import fits; from astropy.wcs import WCS; from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter

def detrend(t, y, win=1.0):
    out = np.empty_like(y)
    for i in range(len(t)):
        w = np.abs(t - t[i]) < win / 2; out[i] = np.median(y[w])
    return y - out

def sector(path, ra, dec, P, T0):
    h = fits.open(path); d = h[1].data; w = WCS(h[2].header)
    x, y = w.all_world2pix(ra, dec, 0); ix, iy = int(round(float(x))), int(round(float(y)))
    q = (d['QUALITY'] == 0) & np.isfinite(d['TIME'])
    t = d['TIME'][q] + 2457000.0 - 2400000.5   # BTJD -> BJD-2400000.5 (~HMJD)
    F = d['FLUX'][q].astype(float); F = F - np.nanpercentile(F.reshape(len(F), -1), 20, axis=1)[:, None, None]
    good = np.isfinite(F).all(axis=(1, 2)); t, F = t[good], F[good]
    if len(t) > 6000:  # 200-s sectors: bin to 10 min to keep the detrend cheap
        k = 3; n = len(t) // k * k; t = t[:n].reshape(-1, k).mean(1); F = F[:n].reshape(-1, k, *F.shape[1:]).mean(1)
    ap = F[:, iy - 1:iy + 2, ix - 1:ix + 2].sum(axis=(1, 2)); med = np.median(ap); lc = detrend(t, ap) / med
    T = t.max() - t.min(); f0 = 1 / P; fg = np.linspace(0.5, 12, 60000); ls = LombScargle(t, lc); pw = ls.power(fg)
    p0 = ls.power(np.linspace(f0 - 0.5 / T, f0 + 0.5 / T, 50)).max()
    edges = np.arange(0.5, 12, 2 / T); blk = [pw[(fg >= a) & (fg < a + 2 / T)].max() for a in edges if abs(a + 1 / T - f0) > 2 / T and ((fg >= a) & (fg < a + 2 / T)).any()]
    rank = float((np.array(blk) >= p0).mean())
    pmap = np.zeros(F.shape[1:])
    for j in range(F.shape[1]):
        for i in range(F.shape[2]):
            s = F[:, j, i]
            if np.median(s) <= 0: continue
            pmap[j, i] = LombScargle(t, detrend(t, s)).power(np.array([f0]))[0]
    ph = ((t - T0) / P) % 1; nb = 20; prof = [float(np.median(lc[(ph >= k / nb) & (ph < (k + 1) / nb)])) for k in range(nb)]
    amp = (max(prof) - min(prof))
    jy, jx = np.unravel_index(np.argmax(pmap), pmap.shape)
    return dict(sector=h[0].header.get('SECTOR'), n=int(len(t)), T=float(T), target_pix=[ix, iy], power_f0=float(p0), rank=rank,
                n_blocks=len(blk), peak_pix=[int(jx), int(jy)], peak_offset_pix=float(np.hypot(jx - ix, jy - iy)),
                pmap_target=float(pmap[iy, ix]), pmap_max=float(pmap.max()), frac_amp_fold=amp, min_phase=float((np.argmin(-np.array(prof)) + 0.5) / nb)), (t, lc, pmap)

if __name__ == '__main__':
    ra, dec, P, T0 = map(float, sys.argv[1:5]); res = []
    for f in sys.argv[5:]:
        r, _ = sector(f, ra, dec, P, T0); res.append(r); print(json.dumps(r))
