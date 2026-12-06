"""Dossier figure for pixel-confirmed eclipse candidates: per star, the ZTF light curve folded on the ephemeris (zoom on
the eclipse, r and g), the strongest in-eclipse ZTF difference-image stamp and one out-of-eclipse stamp (same stretch).
Usage: python clean_dossier_plot.py <claims.json> <diff.jsonl> <lc_dir> <out.png>
claims.json: [{objectid, name, ra, dec, P, T0, ...}]; diff.jsonl from ztf_diffimg_check.py (stamps read from its cache)."""
import json
import os
import sys

import matplotlib
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.environ.get("NSH_WORKDIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = f"{HERE}/raw/ztf_diff"


def stamp(oid, e, ra, dec, half=12):
    h = fits.open(f"{CACHE}/{oid}_{e['ffd']}_{e['band']}.fits")
    hdu = next(x for x in h if x.data is not None)
    x, y = WCS(hdu.header).all_world2pix(ra, dec, 0)
    i, j = int(round(float(x))), int(round(float(y)))
    return hdu.data[max(j - half, 0):j + half + 1, max(i - half, 0):i + half + 1]


def fold_panel(a, c, lc_dir, last):
    for band, col in (("r", "tab:red"), ("g", "tab:green")):
        f = f"{lc_dir}/{c['ra']:.5f}_{c['dec']:+.5f}_{band}.csv"
        if not os.path.exists(f):
            continue
        z = pd.read_csv(f)
        z = z[(z.catflags == 0) & (z.oid == z.oid.value_counts().idxmax())]
        t = z.hjd.values - 2400000.5
        hrs = (((t - c["T0"]) / c["P"] + 0.5) % 1 - 0.5) * c["P"] * 24
        near = np.abs(hrs) < 12
        a.plot(hrs[near], z.mag.values[near], ".", ms=3, color=col, alpha=0.7, label=f"ZTF {band}")
    a.invert_yaxis()
    a.set_xlim(-12, 12)
    a.set_ylabel("mag")
    a.set_title(f"{c['name']}  P = {c['P']:.5f} d", fontsize=9)
    if last:
        a.set_xlabel("hours from predicted primary eclipse")
    a.legend(fontsize=7, loc="lower left")


def pick_epochs(rec):
    ok = [e for e in rec["epochs"] if e.get("snr") is not None]
    ins = [e for e in ok if e["inwin"]]
    ins = [e for e in ins if e["band"] == "r"] or ins  # r preferred: g references carry masked blocks here
    e_in = min(ins, key=lambda e: e["snr"])
    # out-of-eclipse partner: same band, nearest in time (not the lowest |S/N|, which is the baseline epoch itself)
    e_out = min((e for e in ok if not e["inwin"] and e["band"] == e_in["band"]),
                key=lambda e: abs(int(str(e["ffd"])[:8]) - int(str(e_in["ffd"])[:8])))
    return e_in, e_out


def stamp_panels(axes, c, rec):
    e_in, e_out = pick_epochs(rec)
    s_in, s_out = stamp(c["objectid"], e_in, c["ra"], c["dec"]), stamp(c["objectid"], e_out, c["ra"], c["dec"])
    both = np.concatenate([s_in.ravel(), s_out.ravel()])
    v = 6 * 1.4826 * np.nanmedian(np.abs(both - np.nanmedian(both)))  # robust stretch; masked blocks saturate
    for a, s, e, lab in ((axes[0], s_in, e_in, "in eclipse"), (axes[1], s_out, e_out, "out of eclipse")):
        a.imshow(s, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
        a.plot(s.shape[1] // 2, s.shape[0] // 2, "+", color="k", ms=14, mew=0.8)
        a.set_xticks([])
        a.set_yticks([])
        a.set_title(f"diff {e['band']} {str(e['ffd'])[:8]} {lab}\nS/N {e['snr']:+.1f}", fontsize=7)


def main(claims, diff, lc_dir, outp):
    C = json.load(open(claims))
    D = {json.loads(line)["objectid"]: json.loads(line) for line in open(diff)}
    fig, ax = plt.subplots(len(C), 3, figsize=(11, 2.6 * len(C)), gridspec_kw=dict(width_ratios=[2.2, 1, 1]))
    for k, c in enumerate(C):
        fold_panel(ax[k, 0], c, lc_dir, k == len(C) - 1)
        stamp_panels(ax[k, 1:], c, D[c["objectid"]])
    fig.suptitle("ZTF photometry folded on the scan ephemeris, and ZTF difference images (science - reference; blue = flux lost; "
                 "saturated rectangles are IPAC masked blocks)", fontsize=9)
    fig.tight_layout()
    fig.savefig(outp, dpi=90)
    print("wrote", outp)


if __name__ == "__main__":
    main(*sys.argv[1:5])
