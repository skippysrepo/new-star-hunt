#!/usr/bin/env python3
"""Vet plot for ZTF eclipse candidates: all fields, both bands, folded per field.

Usage: ztf_vet_plot.py <nov.csv> <outdir> [--only-novel] [--top 12] [--plots N] [--workers 8] [--cache raw/ztf_vet]

The ephemeris is re-derived from the IRSA r light curve of the discovery field with the
scanner's own scan_star; the eclipse must then reappear in an independent (field, band) group.

A real eclipsing binary dips at the same phase in every ZTF field/CCD that
covers it and in both g and r. A quadrant systematic shows up in one field only.
Writes <outdir>/<objectid>.png and a CSV of per-field in-window depths.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))


def fetch(ra, dec, band, cache: Path):
    """IRSA light curve for one band; both bands come from one request (IRSA latency is per request)."""
    import io
    import requests

    f = cache / f"{ra:.5f}_{dec:+.5f}_{band}.csv"
    if f.exists():
        return pd.read_csv(f)
    u = (f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{ra}%20{dec}%200.000417"
         f"&FORMAT=csv&BAD_CATFLAGS_MASK=32768")
    for _ in range(3):
        try:
            r = requests.get(u, timeout=180)
            if r.status_code == 200:
                z = pd.read_csv(io.StringIO(r.text))
                if "filtercode" not in z or "hjd" not in z:  # an error page, not "no data": do not cache
                    continue
                for b in "gri":
                    zb = z[z.filtercode == f"z{b}"] if "filtercode" in z else z.iloc[:0]
                    zb.to_csv(cache / f"{ra:.5f}_{dec:+.5f}_{b}.csv", index=False)
                return pd.read_csv(f)
        except Exception:  # noqa: BLE001
            pass
    return None


def reephem(c, z):
    """Re-derive the ephemeris from the IRSA r light curve of the discovery field with the scanner itself,
    so the gate does not depend on which scanner version (or how good an ephemeris) found the candidate."""
    import ztf_eclipse_scan as S

    try:
        dfield = int(str(c["file"]).split("_")[1])
    except Exception:  # noqa: BLE001
        return None
    g = z[z.field == dfield]
    if g.empty:
        return None
    g = max((x for _, x in g.groupby(["ccdid", "qid"])), key=len)
    t = g.hjd.values - 2400000.5
    o = np.argsort(t)
    r = S.scan_star(c["objectid"], c["ra"], c["dec"], t[o], g.mag.values[o].astype(float),
                    g.magerr.values[o].astype(float), np.zeros(len(g), int), set())
    return r


def group_depths(c, cache: Path, refit: bool = True):
    """Fold every (band, field, ccd, quadrant) group of one candidate on its ephemeris
    (re-derived from the discovery-field IRSA data when possible)."""
    eph = dict(period=c["period"], t0_hmjd=c["t0_hmjd"], width=c["width"], depth_in=c["depth_in"], refit=False)
    rows, data = [], {}
    for band in "rg":
        z = fetch(c["ra"], c["dec"], band, cache)
        if z is None:
            rows.append(dict(objectid=c["objectid"], band=band, fetch_failed=True))
            continue
        if z.empty:
            continue
        data[band] = z[(z.catflags == 0) & (z.magerr < 0.25)]
    if refit and "r" in data:
        r = reephem(c, data["r"])
        if r is not None:
            eph = dict(period=r["period"], t0_hmjd=r["t0_hmjd"], width=r["width"], depth_in=r["depth_in"], refit=True,
                       refit_score=r["score"], refit_sec_phase=r["sec_phase"], refit_sec_snr=r["sec_snr"],
                       refit_period_ratio=r["period"] / c["period"], refit_p2_diff_sig=r.get("p2_diff_sig", np.nan))
    P, t0, w = eph["period"], eph["t0_hmjd"], eph["width"]
    for band, z in data.items():
        for (fld, ccd, q), g in z.groupby(["field", "ccdid", "qid"]):
            if len(g) < 30:
                continue
            ph = ((g.hjd - 2400000.5 - t0) / P + 0.25) % 1 - 0.25
            inw = np.abs(ph) < w / 2
            out = np.abs(ph) > 2 * w
            base = g.mag[out].median()
            sig = max(1.4826 * float(np.median(np.abs(g.mag[out] - base))), 0.005)
            dep = float(g.mag[inw].median() - base) if inw.sum() else np.nan
            rows.append(dict(objectid=c["objectid"], band=band, field=fld, ccd=ccd, qid=q, n=len(g),
                             n_in=int(inw.sum()), depth_in=dep, sig=sig,
                             snr=dep / (sig / np.sqrt(inw.sum())) if inw.sum() else np.nan))
    return rows, data, eph


def plot_one(c, data, path, eph=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    P, t0 = (eph or c)["period"], (eph or c)["t0_hmjd"]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    for k, band in enumerate("rg"):
        z = data.get(band)
        if z is None:
            continue
        for (fld, ccd, q), g in z.groupby(["field", "ccdid", "qid"]):
            if len(g) < 30:
                continue
            ph = ((g.hjd - 2400000.5 - t0) / P + 0.25) % 1 - 0.25
            ax[k].plot(ph, g.mag, ".", ms=2, label=f"f{fld} c{ccd} q{q} n={len(g)}")
        ax[k].invert_yaxis()
        ax[k].legend(fontsize=7)
        ax[k].set_title(f"ZTF {band}  P={P:.5f} d  {c['ra']:.5f} {c['dec']:+.5f}")
        ax[k].set_xlabel("phase")
    fig.tight_layout()
    fig.savefig(path, dpi=75)
    plt.close(fig)


def prerank(d: pd.DataFrame) -> pd.Series:
    """Mean percentile rank of five scanner features that separate real eclipses from artifacts.

    Fit on field 611 (39 consistent vs 296 contradicted by the cross-field gate): AUC 0.954, and the top
    20% held 38 of the 39 consistent, against AUC 0.74 for the scanner score. Higher = more likely real:
    eclipse depth close to the deepest dip (depth_in / max_dip), longer period, more of the dips inside
    the eclipse window, dips not shared with other candidates' nights, and fewer candidates from the
    same quadrant file (artifact-heavy quadrants produce many).
    """
    f = pd.DataFrame({
        "depth_ratio": d.depth_in / d.max_dip,
        "period": d.period,
        "frac_dips_in": d.frac_dips_in,
        "shared_frac": -d.shared_frac.fillna(0),
        "quad_novel": -d.file.map(d.file.value_counts()),
    }, index=d.index)
    return f.rank(pct=True).fillna(0.5).mean(axis=1)


def select(d: pd.DataFrame, a) -> pd.DataFrame:
    """Candidates to vet: unlisted only (--only-novel), an id list, the prerank top fraction, then --top by score."""
    if a.only_novel:
        d = d[d.novel_targeted.fillna(False).astype(bool)]
    if a.ids:
        keep = {int(x) for x in a.ids.read_text().split()}
        d = d[d.objectid.astype("int64").isin(keep)]
    if a.prerank_frac < 1 and len(d):
        d = d.assign(prerank=prerank(d))
        d = d.sort_values("prerank", ascending=False).head(max(1, int(np.ceil(a.prerank_frac * len(d)))))
    return d.sort_values("score", ascending=False).head(a.top)


def gate(c: dict, e: dict, pf: pd.DataFrame) -> dict:
    """Consistency gate: the eclipse must reappear, significantly, in an independent (field, band) group.

    Three outcomes: consistent, contradicted (independent groups sample the eclipse window and see
    nothing), or uninformative (no independent group has >= 3 in-window points: no evidence either way;
    these go to a separate queue, they are not rejections). A different field is the strong test; g in
    the discovery field shares the pixels and is counted separately."""
    oid = c["objectid"]
    dep = float(e["depth_in"])
    g = pf[pf.objectid == oid]
    failed = bool((g.fetch_failed == True).any())  # noqa: E712
    g = g[g.n_in.notna()]
    dfield = int(str(c["file"]).split("_")[1])
    ind = g[(g.field != dfield) | (g.band != "r")]
    inf = ind[ind.n_in >= 3]
    ok = inf[(inf.depth_in >= 0.5 * dep) & (inf.snr >= 3)]
    contra = inf[inf.depth_in < 0.25 * dep]
    if failed and inf.empty:
        status = "fetch_failed"
    elif inf.empty:
        status = "uninformative"
    elif len(ok) >= 1 and len(ok) > len(contra):
        status = "consistent"
    else:
        status = "contradicted"
    return dict(objectid=oid, groups=len(g), indep_informative=len(inf), indep_consistent=len(ok),
                indep_other_field=int((ok.field != dfield).sum()), indep_contradict=len(contra), fetch_failed=failed,
                status=status, consistent=status == "consistent", **{f"eph_{k}": v for k, v in e.items()})


def main(argv=None) -> int:
    from concurrent.futures import ThreadPoolExecutor

    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--only-novel", action="store_true")
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--plots", type=int, default=None, help="plot only the N best (default: all checked)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cache", type=Path, default=Path("raw/ztf_vet"))
    ap.add_argument("--prerank-frac", type=float, default=1.0,
                    help="vet only this top fraction by prerank() (dense fields; 1 = all)")
    ap.add_argument("--ids", type=Path, default=None, help="file of objectids to vet (whitespace separated)")
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)
    a.cache.mkdir(parents=True, exist_ok=True)
    recs = select(pd.read_csv(a.inp), a).to_dict(orient="records")
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda c: group_depths(c, a.cache), recs))
    rows = [r for rr, _, _ in res for r in rr]
    ephs = {c["objectid"]: e for c, (_, _, e) in zip(recs, res)}
    nplot = len(recs) if a.plots is None else a.plots
    for c, (_, data, e) in list(zip(recs, res))[:nplot]:
        plot_one(c, data, a.outdir / f"{c['objectid']}.png", e)
    pf = pd.DataFrame(rows)
    for col in ("fetch_failed", "n_in", "depth_in", "field", "band", "snr"):
        if col not in pf:
            pf[col] = np.nan
    pf.to_csv(a.outdir / "per_field_depths.csv", index=False)
    summ = [gate(c, ephs[c["objectid"]], pf) for c in recs]
    sm = pd.DataFrame(summ)
    sm.to_csv(a.outdir / "consistency.csv", index=False)
    print(sm.to_string())
    print("status:", sm.status.value_counts().to_dict(), "of", len(sm),
          "consistent in another field:", int((sm.consistent & (sm.indep_other_field > 0)).sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
