"""Blend test for an eclipsing candidate at ZTF resolution: fetch the DR23 light curve of EVERY ZTF object within R arcsec
(all fields, all filters), fold on the candidate's ephemeris (no refit) and measure the in-eclipse minus out-of-eclipse
median magnitude. The eclipser's objects show the eclipse at full depth; a resolved neighbour shows ~0 (or a small PSF-leak
dip). Output: one line per ZTF object, sorted by separation.
Usage: python ztf_neighbour_eclipse.py <ra> <dec> <P> <T0_hmjd> [R=12] [w_phase]"""
import os, sys, json, numpy as np, pyvo
sys.path.insert(0, os.path.dirname(__file__)); import ztflc
from astropy.coordinates import SkyCoord; import astropy.units as u

def main(ra, dec, P, T0, R=12.0, w=None):
    w = w or float(np.clip(0.25 / P, 0.006, 0.05))
    s = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
    m = s.run_sync(f"""select oid, ra, dec, filtercode, ngoodobs from ztf_objects_dr24
        where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{R/3600}))=1""").to_table()
    rows = {int(r['objectid']): r for r in ztflc.fetch_lean(ztflc.partition_path(ra, dec), [int(x) for x in m['oid']])}
    c0 = SkyCoord(ra * u.deg, dec * u.deg); out = []
    for r in m:
        o = int(r['oid']); sep = float(c0.separation(SkyCoord(float(r['ra']) * u.deg, float(r['dec']) * u.deg)).arcsec)
        L = rows.get(o)
        if L is None: out.append(dict(oid=o, sep=sep, filt=str(r['filtercode']), status='no lc')); continue
        lc = L['lightcurve']; t = np.asarray(lc['hmjd']); mag = np.asarray(lc['mag']); cf = np.asarray(lc['catflags'])
        ok = (cf == 0) & np.isfinite(mag); t, mag = t[ok], mag[ok]
        ph = ((t - T0) / P + 0.5) % 1 - 0.5; ins = np.abs(ph) < w / 2; sec = np.abs(np.abs(ph) - 0.5) < w / 2
        d = float(np.median(mag[ins]) - np.median(mag[~ins & ~sec])) if ins.sum() >= 3 else float('nan')
        mad = 1.4826 * np.median(np.abs(mag[~ins] - np.median(mag[~ins]))) if (~ins).sum() > 10 else float('nan')
        out.append(dict(oid=o, sep=round(sep, 2), ra=float(r['ra']), dec=float(r['dec']), filt=str(r['filtercode']), n=int(len(t)), n_in=int(ins.sum()),
                        med=round(float(np.median(mag)), 3), dmag_in=round(d, 3), snr=round(d / (mad / np.sqrt(max(ins.sum(), 1))), 1) if mad > 0 else None))
    out.sort(key=lambda x: x['sep'])
    for x in out: print(json.dumps(x))
    return out

if __name__ == '__main__':
    a = [float(x) for x in sys.argv[1:]]
    main(*a)
