"""Stage 10d: pixel-level check of a ZTF eclipse in the public difference images (IRSA), independent of the PSF-catalogue
light curve that found it.

Why: a phase-coherent search over thousands of epochs can stack a handful of bad catalogue points into a narrow "eclipse".
A real eclipse removes flux from the star, so the IPAC difference image (science minus reference) at an in-eclipse epoch
shows a negative point source at the target, with about the flux the light curve says was lost. Out of eclipse it shows
nothing. A real 0.3-0.6 mag eclipse at r ~ 18.5 also triggers public ZTF alerts; a candidate with no alert object at all
is suspect until this test passes.

Per star: every public (programid 1) epoch that the light curve puts inside the eclipse window and > 3 robust sigma faint,
plus up to 16 seeded random public epochs outside the window. For each, a 40" difference-image cutout; flux in a 2.5 px
radius aperture at the target (WCS), noise from the same aperture at 24 positions on a 7-11 px ring; expected flux from the
catalogue magnitudes and the image's MAGZP (an aperture of 2.5 px holds about 0.7 of the PSF at 2" seeing, so a real dip
gives ratio ~0.5-1.0). Localisation: the same aperture on a 0.5" sky grid out to 5", each point minus its own
out-of-eclipse median, stacked over in-eclipse epochs with S/N <= -3 in noise units; the deepest grid point must lie
within 2.0" (about one ZTF FWHM) of the target, so a neighbour's eclipse cannot pass and static subtraction residuals cancel. Every epoch is measured against the median out-of-eclipse flux of its own band (reference-image
offsets cancel); an epoch whose aperture lands on a masked block (constant fill) is dropped. Verdict PIXEL_CONFIRMED: median in-eclipse S/N <= -3, median ratio >= 0.3, and median out-of-eclipse
|S/N| < 2, and the same for out-of-eclipse epochs with seeing at least the median in-eclipse seeing (FITS SEEING;
a static residual that deepens in bad seeing cannot pass). PIXEL_REFUTED: median in-eclipse S/N > -1.5. Else PIXEL_UNCLEAR.
Light curves come from the vetting cache (<lc_dir>/{ra:.5f}_{dec:+.5f}_{band}.csv, IRSA format) or the IRSA light-curve API.
Env NSH_DIFF_NOUT (default 16) sets the out-of-eclipse sample; raise it when the seeing-matched control lacks frames.
Usage: python ztf_diffimg_check.py <in.csv with objectid,ra,dec,best_period_d,eph_t0_hmjd[,width]> <lc_dir> <out.jsonl>
"""
import io
import json
import os
import sys
import urllib.request

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

IBE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
LCAPI = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
HERE = os.environ.get("NSH_WORKDIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = f"{HERE}/raw/ztf_diff"


def download(url, p, timeout):
    """Fetch url into p atomically: a timed-out read must not leave an empty file that later reads as 'no data'."""
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return
    os.makedirs(os.path.dirname(p), exist_ok=True)
    b = urllib.request.urlopen(url, timeout=timeout).read()
    with open(p + ".part", "wb") as fh:
        fh.write(b)
    os.replace(p + ".part", p)


def light_curve(lc_dir, ra, dec, band):
    p = f"{lc_dir}/{ra:.5f}_{dec:+.5f}_{band}.csv"
    download(f"{LCAPI}?POS=CIRCLE+{ra}+{dec}+0.0004&BANDNAME={band}&FORMAT=csv", p, 300)
    d = pd.read_csv(p)
    if d.empty:
        return d
    d = d[d.catflags == 0]
    return d[d.oid == d.oid.value_counts().idxmax()]


def cutout_url(r, ra, dec):
    ffd = str(int(r.filefracday))
    fn = (f"ztf_{ffd}_{int(r.field):06d}_{r.filtercode}_c{int(str(r.ccdid), 0):02d}_o_q{int(str(r.qid), 0)}"
          "_scimrefdiffimg.fits.fz")
    return f"{IBE}/{ffd[:4]}/{ffd[4:8]}/{ffd[8:]}/{fn}?center={ra},{dec}&size=40arcsec&gzip=false"


def fetch(url, key):
    p = f"{CACHE}/{key}.fits"
    download(url, p, 180)
    return fits.open(p)


def aperture(img, x, y, rad=2.5):
    yy, xx = np.indices(img.shape)
    m = (xx - x) ** 2 + (yy - y) ** 2 <= rad ** 2
    return float(np.nansum(img[m]))


def masked(img, x, y, rad=2.5):
    """True when the target aperture sits on a masked block (IPAC fills those with a near-constant value, e.g. -4500):
    far flatter than the cutout's own pixel noise, or far off its median level."""
    yy, xx = np.indices(img.shape)
    v = img[(xx - x) ** 2 + (yy - y) ** 2 <= rad ** 2]
    if np.isnan(v).any():
        return True
    med = np.nanmedian(img)
    s = 1.4826 * np.nanmedian(np.abs(img - med))
    return bool(np.std(v) < 0.2 * s or abs(np.median(v) - med) > 30 * s)


def measure(h, ra, dec):
    hdu = next(x for x in h if x.data is not None)
    img = hdu.data.astype(float)
    x, y = WCS(hdu.header).all_world2pix(ra, dec, 0)
    if masked(img, x, y):
        raise ValueError("masked aperture")
    f0 = aperture(img, x, y)
    ring = [aperture(img, x + r * np.cos(a), y + r * np.sin(a)) for r in (7, 9, 11)
            for a in np.linspace(0, 2 * np.pi, 8, endpoint=False)]
    noise = 1.4826 * np.median(np.abs(np.array(ring) - np.median(ring)))
    bg = np.median(ring)
    w = WCS(hdu.header)
    cosd = np.cos(np.radians(dec))
    gx, gy = w.all_world2pix(ra + GRID[:, 0] / 3600 / cosd, dec + GRID[:, 1] / 3600, 0)
    grid = [aperture(img, a, b) - bg for a, b in zip(gx, gy)]
    return f0 - bg, noise, float(hdu.header.get("MAGZP", np.nan)), grid, float(hdu.header.get("SEEING", np.nan))


# sky offsets (arcsec east, north) of the dip-map apertures, 0.5" steps out to 5"
GRID = np.array([(dx / 2, dy / 2) for dx in range(-10, 11) for dy in range(-10, 11) if dx * dx + dy * dy <= 100], float)
LOC_MAX = 2.0  # arcsec, about one ZTF FWHM; farther sources are the blend (10b) and host (10c) tests' job


def dip_offset(epochs_):
    """Stack in-eclipse minus out-of-eclipse aperture flux (per band, per sky position) in noise units; return the
    distance (arcsec) of the deepest grid point from the target. Static image features cancel in the subtraction."""
    acc = np.zeros(len(GRID))
    n = 0
    for band in {e["band"] for e in epochs_}:
        es = [e for e in epochs_ if e["band"] == band]
        base = [e["grid"] for e in es if not e["inwin"]]
        if len(base) < 2:
            continue
        b0 = np.median(np.array(base), axis=0)
        for e in es:
            if e["inwin"] and e["snr"] is not None and e["snr"] <= -3:
                acc += (np.array(e["grid"]) - b0) / e["noise"]
                n += 1
    if not n:
        return None
    k = int(np.argmin(acc))
    return float(np.hypot(*GRID[k]))


def seeing_matched_out(ins, outs):
    """Median |S/N| of out-of-eclipse epochs whose seeing is at least the median in-eclipse seeing. A star's own static
    subtraction residual deepens in bad seeing, and catalogue-faint epochs can be bad-seeing epochs; a real eclipse is
    absent from equally bad out-of-eclipse frames. None (no verdict possible) with fewer than 2 such epochs."""
    si = [e["seeing"] for e in ins if np.isfinite(e.get("seeing", np.nan))]
    if not si:
        return None
    lim = float(np.median(si))
    m = [abs(e["snr"]) for e in outs if np.isfinite(e.get("seeing", np.nan)) and e["seeing"] >= lim]
    return float(np.median(m)) if len(m) >= 2 else None


def epochs(row, lc_dir, n_out=int(os.environ.get("NSH_DIFF_NOUT", 16)), seed=7):
    P, T0 = float(row.best_period_d), float(row.eph_t0_hmjd)
    w = max(float(getattr(row, "width", 0.01) or 0.01), 0.004)
    sel = []
    for band in ("r", "g"):
        d = light_curve(lc_dir, float(row.ra), float(row.dec), band)
        if d.empty:
            continue
        t = d.hjd.values - 2400000.5
        m = d.mag.values
        ph = ((t - T0) / P + 0.5) % 1 - 0.5
        inn = np.abs(ph) < w / 2
        med = np.median(m[~inn])
        sig = 1.4826 * np.median(np.abs(m[~inn] - med))
        pub = d.programid.values == 1
        d = d.assign(t=t, ph=ph, med=med, inwin=inn)
        sel.append(d[inn & pub & (m > med + 3 * sig)])
        out = d[(np.abs(ph) > 2 * w) & pub]
        sel.append(out.sample(min(n_out // 2, len(out)), random_state=seed))
    return pd.concat(sel) if sel else pd.DataFrame()


def measure_epochs(row, lc_dir):
    ra, dec = float(row.ra), float(row.dec)
    out = []
    for r in epochs(row, lc_dir).itertuples():
        try:
            f, noise, zp, grid, see = measure(fetch(cutout_url(r, ra, dec), f"{row.objectid}_{int(r.filefracday)}_{r.filtercode}"),
                                              ra, dec)
        except Exception as e:  # noqa: BLE001 - recorded per epoch, the verdict uses the rest
            out.append(dict(ffd=int(r.filefracday), error=str(e)[:100]))
            continue
        exp = 10 ** (-0.4 * (r.mag - zp)) - 10 ** (-0.4 * (r.med - zp))  # negative: flux lost relative to median
        out.append(dict(ffd=int(r.filefracday), band=r.filtercode, inwin=bool(r.inwin), dmag=round(r.mag - r.med, 3),
                        flux=round(f, 1), noise=round(noise, 1), exp=round(exp, 1), seeing=round(see, 2),
                        grid=[round(g, 1) for g in grid]))
    return out


def apply_baseline(eps):
    """Each epoch relative to the median out-of-eclipse flux of its own band (removes reference-image offsets)."""
    for band in {e["band"] for e in eps if "band" in e}:
        es = [e for e in eps if e.get("band") == band]
        base = [e["flux"] for e in es if not e["inwin"]]
        b0 = float(np.median(base)) if len(base) >= 2 else 0.0
        for e in es:
            e["base"] = round(b0, 1)
            e["snr"] = round((e["flux"] - b0) / e["noise"], 2) if e["noise"] > 0 else None
            e["ratio"] = round((e["flux"] - b0) / e["exp"], 2) if e["inwin"] and e["exp"] != 0 else None


def _median(v):
    return float(np.median(v)) if v else None


def summarise(eps):
    ok = [e for e in eps if e.get("snr") is not None]
    ins = [e for e in ok if e["inwin"]]
    outs = [e for e in ok if not e["inwin"]]
    return dict(n_in=len(ins), n_out=len(outs), median_snr_in=_median([e["snr"] for e in ins]),
                median_ratio_in=_median([e["ratio"] for e in ins]), median_abs_snr_out=_median([abs(e["snr"]) for e in outs]),
                dip_offset_arcsec=dip_offset(ok), median_abs_snr_out_seeing_matched=seeing_matched_out(ins, outs))


def verdict(m):
    s_in, s_out, off, s_match = (m["median_snr_in"], m["median_abs_snr_out"], m["dip_offset_arcsec"],
                                 m["median_abs_snr_out_seeing_matched"])
    if s_in is None:
        return "PIXEL_NO_PUBLIC_ECLIPSE"
    if (s_in <= -3 and (m["median_ratio_in"] or 0) >= 0.3 and (s_out is None or s_out < 2) and off is not None
            and off <= LOC_MAX and s_match is not None and s_match < 2):
        return "PIXEL_CONFIRMED"
    return "PIXEL_REFUTED" if s_in > -1.5 else "PIXEL_UNCLEAR"


def star(row, lc_dir):
    eps = measure_epochs(row, lc_dir)
    apply_baseline(eps)
    m = summarise(eps)
    res = dict(objectid=int(row.objectid), epochs=eps)
    res.update(verdict=verdict(m), n_in=m["n_in"], n_out=m["n_out"], median_snr_in=m["median_snr_in"],
               median_ratio_in=m["median_ratio_in"], median_abs_snr_out=m["median_abs_snr_out"],
               dip_offset_arcsec=m["dip_offset_arcsec"],
               median_abs_snr_out_seeing_matched=m["median_abs_snr_out_seeing_matched"])
    return res


if __name__ == "__main__":
    df = pd.read_csv(sys.argv[1])
    lc_dir, outp = sys.argv[2], sys.argv[3]
    with open(outp, "w") as fh:
        for row in df.itertuples():
            r = star(row, lc_dir)
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["objectid"], r["verdict"], "in", r["n_in"], "S/N", r["median_snr_in"], "ratio", r["median_ratio_in"],
                  "out|S/N|", r["median_abs_snr_out"], "dip_offset", r["dip_offset_arcsec"], flush=True)
