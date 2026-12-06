"""Discovery figure for one finalist: ZTF per-filter phased light curves (detrended, per-object median-aligned) at P_orb
with binned medians, PS1 DR2 phased residuals on the same ephemeris, and the ZTF r-band periodogram.
Usage: python dossier_figure.py <cid> <P_orb> <T0_hmjd> <out.png> [ra dec]"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__)); import stage4_period as S4, stage5_ps1 as S5
from astropy.timeseries import LombScargle
COL = {'g': '#2a9d3a', 'r': '#c0392b', 'i': '#6c3483'}; PCOL = {1: '#2a9d3a', 2: '#c0392b', 3: '#6c3483', 4: '#b9770e', 5: '#555555'}
PNAME = {1: 'g', 2: 'r', 3: 'i', 4: 'z', 5: 'y'}

def binned(ph, y, nb=20):
    e = np.linspace(0, 1, nb + 1); c = 0.5 * (e[1:] + e[:-1]); m = np.full(nb, np.nan)
    for k in range(nb):
        w = (ph >= e[k]) & (ph < e[k + 1])
        if w.sum() >= 3: m[k] = np.median(y[w])
    ok = np.isfinite(m); return c[ok], m[ok]

def main(cid, P, T0, out, ra=None, dec=None):
    D = S4.load(cid)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for f in ('g', 'r', 'i'):
        if f not in D: continue
        t, m, e = D[f]; y, _ = S4.period.detrend(t, m); ph = ((t - T0) / P) % 1
        ax[0].plot(np.r_[ph, ph + 1], np.r_[y, y], '.', ms=1.5, color=COL[f], alpha=0.25)
        bc, bm = binned(ph, y)
        ax[0].plot(np.r_[bc, bc + 1], np.r_[bm, bm], '-o', ms=3, color=COL[f], label=f'ZTF {f} (n={len(t)})')
    ax[0].invert_yaxis(); ax[0].set_ylim(0.25, -0.25); ax[0].set_xlabel(f'phase (P = {P:.7f} d, T0 = HMJD {T0:.4f})')
    ax[0].set_ylabel('detrended mag'); ax[0].legend(fontsize=8, loc='lower right'); ax[0].set_title('ZTF DR23, 2018-2024')
    if ra is not None:
        d = S5.ps1(ra, dec, cid); d = d.copy(); d['res'] = d.mag - d.groupby('filterID').mag.transform('median')
        for fid, s in d.groupby('filterID'):
            ph = ((s.obsTime.values - T0) / P) % 1
            ax[1].plot(np.r_[ph, ph + 1], np.r_[s.res.values, s.res.values], 'o', ms=4, color=PCOL[int(fid)], label=f'PS1 {PNAME[int(fid)]} (n={len(s)})')
        ax[1].invert_yaxis(); ax[1].set_ylim(0.3, -0.3); ax[1].legend(fontsize=8, loc='lower right')
        ax[1].set_xlabel('phase (same ephemeris, extrapolated ~4000 d back)'); ax[1].set_title('Pan-STARRS1 DR2, 2010-2014 (independent)')
    t, m, e = D['r']; y, _ = S4.period.detrend(t, m); fg = np.linspace(0.02, 12, 120000); pw = LombScargle(t, y, e).power(fg)
    ax[2].plot(fg, pw, lw=0.6, color='k'); ax[2].axvline(2 / P, color=COL['r'], ls=':', lw=1)
    ax[2].set_xlabel('frequency (c/d)'); ax[2].set_ylabel('LS power'); ax[2].set_title(f'ZTF r periodogram; dotted = 2/P_orb = {2 / P:.4f} c/d')
    fig.suptitle(f'ZTF {cid}', fontsize=11); fig.tight_layout(); fig.savefig(out, dpi=110); plt.close(fig)

if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), float(a[1]), float(a[2]), a[3], *(float(x) for x in a[4:6]))
