"""Stage-11 visual receipt: for each star, TESS 3x3-aperture light curve (all cached sectors, 2-day running-median
detrend as in tess_eclipse_confirm) folded on the ZTF ephemeris with NO refit, zoomed to +-0.15 phase around the predicted
primary eclipse (phase 0) and showing phase 0.5. One panel per star.
Usage: python tess_eb_figure.py <codex csv> <summary jsonl> <out.png> [verdicts=TESS_CONFIRMED]"""
import os, sys, glob, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
sys.path.insert(0, os.path.dirname(__file__)); import tess_eclipse_confirm as T
HERE = os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def lc(path, ra, dec):
    h = fits.open(path); D = h[1].data; wcs = WCS(h[2].header)
    x, y = wcs.all_world2pix(ra, dec, 0); ix, iy = int(round(float(x))), int(round(float(y)))
    q = (D['QUALITY'] == 0) & np.isfinite(D['TIME']); t = D['TIME'][q] + 2457000.0 - 2400000.5
    F = D['FLUX'][q].astype(float); F = F - np.nanpercentile(F.reshape(len(F), -1), 20, axis=1)[:, None, None]
    ok = np.isfinite(F).all(axis=(1, 2)); t, F = t[ok], F[ok]
    ap = F[:, iy - 1:iy + 2, ix - 1:ix + 2].sum(axis=(1, 2)); med = np.median(ap)
    return t, (ap - T.running_median(t, ap, 2.0)) / med, int(h[0].header['SECTOR'])

def _sector_files(oid):
    """Cached TESS cutouts for one star; sectors >= 1000 (one-week 2026 products) excluded as in tess_eclipse_summary."""
    return sorted(f for f in glob.glob(f"{HERE}/raw/tess_eb/{oid}_s*/*.fits") if int(f.split('_s')[-1].split('/')[0]) < 1000)

def _ylim(s):
    lo = np.nanpercentile(np.r_[[x for x in s['depth_ap3']]] * 100, 0) if s['depth_ap3'] else -5
    if not np.isfinite(lo): return -5, 2
    return min(-3 * abs(lo), -1.0), max(1.5 * abs(lo), 0.8)

def panel(ax, s, r):
    P, T0 = float(r.best_period_d), float(r.eph_t0_hmjd)
    for k, f in enumerate(_sector_files(s['objectid'])):
        try: t, y, sec = lc(f, float(r.ra), float(r.dec))
        except Exception: continue
        ph = ((t - T0) / P + 0.5) % 1 - 0.5  # primary at 0
        ax.plot(ph, y * 100, '.', ms=1, alpha=0.35, label=f's{sec}')
        # binned median
        b = np.linspace(-0.5, 0.5, 401); i = np.digitize(ph, b)
        bm = np.array([np.median(y[i == j]) if (i == j).sum() >= 3 else np.nan for j in range(1, len(b))])
        ax.plot(0.5 * (b[1:] + b[:-1]), bm * 100, '-', lw=0.8, color=f'C{k}')
    w = float(np.clip(0.25 / P, 0.006, 0.05)); half = max(0.12, 4 * w)
    ax.axvspan(-w / 2, w / 2, color='k', alpha=0.08)
    ax.set_xlim(-half, half); ax.set_ylim(*_ylim(s))
    ax.set_title(f"ZTF {s['objectid']}\nP={P:.5f} d  Fisher p={s['fisher_p']:.1e}", fontsize=8)
    ax.tick_params(labelsize=7); ax.legend(fontsize=5, markerscale=4, loc='lower right', ncol=2)

def main(csv, summ, out, verdicts=('TESS_CONFIRMED',)):
    df = pd.read_csv(csv).set_index('objectid')
    S = [json.loads(l) for l in open(summ) if l.startswith('{')]
    S = sorted([s for s in S if s['verdict'] in verdicts], key=lambda s: s['fisher_p'])
    n = len(S); nc = 4; nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.0 * nr), squeeze=False)
    for ax, s in zip(axs.flat, S): panel(ax, s, df.loc[s['objectid']])
    for ax in list(axs.flat)[n:]: ax.axis('off')
    fig.supxlabel('phase on the ZTF ephemeris (no refit); shaded = predicted primary-eclipse window', fontsize=9)
    fig.supylabel('TESS 3x3 aperture, detrended flux (%)', fontsize=9)
    fig.tight_layout(); fig.savefig(out, dpi=130); print('wrote', out, n)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], tuple(sys.argv[4].split(',')) if len(sys.argv) > 4 else ('TESS_CONFIRMED',))
