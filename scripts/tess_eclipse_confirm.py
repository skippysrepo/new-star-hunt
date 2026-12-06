"""Independent-instrument test for a ZTF eclipsing-binary candidate using TESS FFI cutouts (MAST TESScut), with no refit.
The ZTF ephemeris (P, T0 of primary eclipse) predicts where the eclipses fall in each TESS sector. Per sector:
background-subtract (20th percentile per frame), 1-pixel and 3x3 apertures on the target, quality==0, 2-day running-median detrend.
Statistic: mean detrended flux inside the predicted eclipse window (|phase| < w/2) minus the out-of-window median; the same
statistic at every other phase offset (step w/2) gives the null -> rank (fraction of offsets at least as deep).
Localisation: the in-window minus out-of-window flux per pixel, in units of that pixel's own noise; the deepest pixel should be the target.
Usage: python tess_eclipse_confirm.py <candidates.csv> <out.jsonl> [objectid ...]"""
import os, sys, json, time, zipfile, io, glob, urllib.request, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits; from astropy.wcs import WCS
HERE = os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RAW = f'{HERE}/raw/tess_eb'

def sectors(ra, dec):
    u = f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}&radius=0'
    return [int(r['sector']) for r in json.load(urllib.request.urlopen(u, timeout=120))['results']]

def cutout(oid, ra, dec, s, size=11):
    d = f'{RAW}/{oid}_s{s}'
    hit = glob.glob(f'{d}/*.fits')
    if hit: return hit[0]
    u = f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y={size}&x={size}&sector={s}'
    for k in range(3):
        try:
            b = urllib.request.urlopen(u, timeout=600).read()  # urllib follows the 303 to the staged S3 zip
            os.makedirs(d, exist_ok=True); zipfile.ZipFile(io.BytesIO(b)).extractall(d); return glob.glob(f'{d}/*.fits')[0]
        except Exception as e:
            err = e; time.sleep(10 * (k + 1))
    raise err

def running_median(t, y, win):
    """Median of y over |t - t_i| <= win/2 along axis 0; y may be a light curve or a (time, y, x) cube."""
    out = np.empty_like(y); j0 = 0; j1 = 0; n = len(t)
    for i in range(n):
        while t[j0] < t[i] - win / 2: j0 += 1
        while j1 < n and t[j1] <= t[i] + win / 2: j1 += 1
        out[i] = np.median(y[j0:j1], axis=0)
    return out

def dip_stat(ph, y, w, off):
    d = np.abs(((ph - off + 0.5) % 1) - 0.5) < w / 2
    if d.sum() < 3: return np.nan, int(d.sum())
    return float(np.mean(y[d]) - np.median(y[~d])), int(d.sum())

def sector_test(path, ra, dec, P, T0, w):
    h = fits.open(path); D = h[1].data; wcs = WCS(h[2].header)
    x, y = wcs.all_world2pix(ra, dec, 0); ix, iy = int(round(float(x))), int(round(float(y)))
    q = (D['QUALITY'] == 0) & np.isfinite(D['TIME']); t = D['TIME'][q] + 2457000.0 - 2400000.5
    F = D['FLUX'][q].astype(float); F = F - np.nanpercentile(F.reshape(len(F), -1), 20, axis=1)[:, None, None]
    ok = np.isfinite(F).all(axis=(1, 2)); t, F = t[ok], F[ok]
    if len(t) < 100: return dict(sector=h[0].header.get('SECTOR'), n=int(len(t)), status='too_few')
    ph = ((t - T0) / P) % 1
    # predicted eclipse events actually sampled (>=3 cadences within the window)
    E = np.round((t - T0) / P); inwin = np.abs(((ph + 0.5) % 1) - 0.5) < w / 2; n_events = len(np.unique(E[inwin])) if inwin.any() else 0
    res = dict(sector=int(h[0].header.get('SECTOR')), n=int(len(t)), n_events=int(n_events), target_pix=[ix, iy])
    for name, ap in (('pix1', F[:, iy, ix]), ('ap3', F[:, iy - 1:iy + 2, ix - 1:ix + 2].sum(axis=(1, 2)))):
        med = np.median(ap); yy = (ap - running_median(t, ap, 2.0)) / med
        d0, nin = dip_stat(ph, yy, w, 0.0); offs = np.arange(w / 2, 1 - w / 2 + 1e-9, w / 2)
        null = np.array([dip_stat(ph, yy, w, o)[0] for o in offs if abs(((o + 0.5) % 1) - 0.5) > w]); null = null[np.isfinite(null)]
        res[name] = dict(depth=d0, n_in=nin, rank=float((null <= d0).mean()) if len(null) else None, n_null=int(len(null)),
                         noise=float(np.std(yy)))
    dmap = np.full(F.shape[1:], np.nan)
    if inwin.sum() >= 3:
        RM = running_median(t, F, 2.0)  # one pass over the cube, identical to the per-pixel running median
        for j in range(F.shape[1]):
            for i in range(F.shape[2]):
                s = F[:, j, i]; m = np.median(s)
                if m <= 0: continue
                yy = (s - RM[:, j, i]) / m; sig = 1.4826 * np.median(np.abs(yy - np.median(yy))) / np.sqrt(inwin.sum())
                dmap[j, i] = (np.mean(yy[inwin]) - np.median(yy[~inwin])) / sig if sig > 0 else np.nan
        jy, jx = np.unravel_index(np.nanargmin(dmap), dmap.shape)
        res.update(dip_pix=[int(jx), int(jy)], dip_offset_pix=float(np.hypot(jx - ix, jy - iy)), dip_snr_target=float(dmap[iy, ix]), dip_snr_min=float(np.nanmin(dmap)))
    return res

def star(row):
    oid, ra, dec, P, T0 = int(row.objectid), float(row.ra), float(row.dec), float(row.best_period_d), float(row.eph_t0_hmjd)
    w = float(np.clip(0.25 / P, 0.006, 0.05))  # window: ~6 h, capped to 0.6-5% of the orbit
    out = dict(objectid=oid, ra=ra, dec=dec, P=P, T0=T0, w=w, G=float(row.Gmag) if 'Gmag' in row else None, sectors=[])
    try: S = sectors(ra, dec)
    except Exception as e: out['error'] = f'sector list: {e}'; return out
    for s in S:
        try: out['sectors'].append(sector_test(cutout(oid, ra, dec, s), ra, dec, P, T0, w))
        except Exception as e: out['sectors'].append(dict(sector=s, error=str(e)[:120]))
    return out

if __name__ == '__main__':
    df = pd.read_csv(sys.argv[1]); outp = sys.argv[2]
    if len(sys.argv) > 3: df = df[df.objectid.isin([int(x) for x in sys.argv[3:]])]
    done = set()
    if os.path.exists(outp): done = {json.loads(l)['objectid'] for l in open(outp)}
    rows = [r for r in df.itertuples() if int(r.objectid) not in done]
    with ThreadPoolExecutor(int(os.environ.get('NTHREADS', 6))) as ex:
        for r in ex.map(star, rows):
            open(outp, 'a').write(json.dumps(r) + '\n')
            best = [(x['sector'], x.get('n_events'), (x.get('ap3') or {}).get('rank'), (x.get('ap3') or {}).get('depth'), x.get('dip_offset_pix')) for x in r['sectors']]
            print(r['objectid'], 'P=%.4f' % r['P'], best, r.get('error', ''), flush=True)
