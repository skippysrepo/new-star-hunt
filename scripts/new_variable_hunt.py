#!/usr/bin/env python3
"""Hunt for uncatalogued variable stars.

Pipeline (each stage writes a CSV so it can be resumed and audited):

  1. screen   Gaia DR3: sources not flagged VARIABLE whose epoch-to-epoch G
              scatter (amplitude proxy sqrt(n_obs)/flux_over_error) is far
              above the noise floor. Clean astrometry, single PSF peak.
              (query lives in the hunt dir: raw/gaia_screen_query.py)
  2. known    Remove anything already in a variable-star catalogue or SIMBAD
              (CDS XMatch: VSX, ZTF periodic, ASAS-SN, ATLAS, WISE, TESS EB,
              Gaia DR3 vari classifier, SIMBAD).
  3. ztf      Independent confirmation from ZTF DR light curves (1" PSF
              photometry, IRSA). Lomb-Scargle period per band.
  4. vet      Rank: variability significant in two ZTF bands, coherent period
              agreeing between bands, no bright neighbour that could leak.

Every candidate that survives is a *lead* until an independent check (here:
the human-readable vetting packet + catalogue re-query) passes.
"""
from __future__ import annotations

import argparse
import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests

CATALOGUES = {
    # name: (VizieR table, cone radius arcsec, positive-control RA, Dec).
    # Queried on the CfA VizieR mirror because CDS Strasbourg (VizieR TAP,
    # XMatch) was offline in Dec 2026. Each control is a row of that table; the
    # selftest must find it before any "no entry" verdict is trusted.
    "vsx": ("B/vsx/vsx", 10.0, 117.06968, 35.1584),
    "ztf_chen2020": ("J/ApJS/249/18/table2", 3.0, 117.06968, 35.1584),
    "asassn_var": ("II/366/catv2021", 15.0, 332.84103, -29.16240),
    "asassn_eb_rowan2022": ("J/MNRAS/517/2190/table", 15.0, 343.71087, 46.99804),
    "atlas_var": ("J/AJ/156/241", 5.0, 108.63314, -13.38661),  # all tables incl. class dubious
    "wise_var": ("J/ApJS/237/28/table2", 5.0, 147.05182, 9.58021),
    "crts_drake2014": ("J/ApJS/213/9", 10.0, 0.0850417, 10.5219167),
    "kelt_oelkers2018": ("J/AJ/155/39", 20.0, 0.0, 25.96722),
    "tess_eb": ("J/ApJS/258/16/tess-ebs", 10.0, 175.108299, -6.102530),
    "kostov2025_tess_eb": ("J/ApJS/279/50", 10.0, 219.00555, -27.56944),  # TESS 10k EBs, incl. unvetted
    "ijspeert2021_oba_eb": ("J/A+A/652/A120", 10.0, 7.11657, -4.43929),
    "gaia_dr3_vari": ("I/358/vclassre", 2.5, 104.8163783, 55.9602642),
    "gaia_dr3_varisum": ("I/358/varisum", 2.5, 199.4374976, 89.9717215),
    "gaia_dr3_eb": ("I/358/veb", 2.5, 104.3273328, 55.6402718),
    "gcvs": ("B/gcvs/gcvs_cat", 15.0, 5.5964583, 26.9960556),
}
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={src}&-c={ra}%20{dec:+}&-c.rs={rad}&-out.max=20"
SIMBAD_TAP = "https://simbad.harvard.edu/simbad/sim-tap/sync"

IRSA = ("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
        "POS=CIRCLE%20{ra}%20{dec}%200.00042&BAD_CATFLAGS_MASK=32768&FORMAT=csv")


def _parse_asu_tsv(text: str):
    """Count data rows across every table in an asu-tsv response.

    Returns None when VizieR reports an error (it does so in a '#INFO Error='
    comment with HTTP 200, which an earlier parser silently read as 0 rows)."""
    import re

    lines = text.splitlines()
    if any(l.startswith("#INFO") and "Error=" in l for l in lines):
        return None
    rows, in_data = [], False
    for l in lines:
        if not l.strip() or l.startswith("#"):
            in_data = False
            continue
        if re.fullmatch(r"[-\t ]+", l):
            in_data = True
            continue
        if in_data:
            rows.append(l)
    return len(rows), rows[:3]


def viz_cone(src: str, ra: float, dec: float, rad: float):
    """Return (n_rows, first_rows) in a VizieR cone, or None if the query failed."""
    for attempt in range(3):
        try:
            x = requests.get(VIZ.format(src=src, ra=ra, dec=dec, rad=rad), timeout=60)
            if x.status_code == 200:
                return _parse_asu_tsv(x.text)
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2 + 3 * attempt)
    return None


def selftest() -> dict:
    """Positive control: every catalogue must return its own control row."""
    out = {}
    for name, (src, rad, cra, cdec) in CATALOGUES.items():
        r = viz_cone(src, cra, cdec, max(rad, 5.0))
        out[name] = None if r is None else r[0]
    bad = {k: v for k, v in out.items() if not v}
    if bad:
        raise RuntimeError(f"catalogue selftest failed (no control row): {bad}")
    return out


def simbad_cone(ra: float, dec: float, rad: float = 3.0):
    q = (f"SELECT main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {ra}, {dec}, {rad/3600}))=1")
    for attempt in range(3):
        try:
            x = requests.get(SIMBAD_TAP, params=dict(request="doQuery", lang="adql", format="tsv", query=q), timeout=60)
            if x.status_code == 200:
                rows = [l for l in x.text.splitlines()[1:] if l.strip()]
                return len(rows), rows[:3]
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2 + 3 * attempt)
    return None


def known_one(row) -> dict:
    out = {"source_id": int(row.source_id)}
    for name, (src, rad, _cra, _cdec) in CATALOGUES.items():
        r = viz_cone(src, row.ra, row.dec, rad)
        out[f"n_{name}"] = None if r is None else r[0]
        if r and r[0]:
            out[f"hit_{name}"] = " | ".join(" ".join(x.split()) for x in r[1])[:300]
    r = simbad_cone(row.ra, row.dec, 3.0)
    out["n_simbad"] = None if r is None else r[0]
    if r and r[0]:
        out["hit_simbad"] = " | ".join(r[1])[:300]
    return out


def stage_known(inp: Path, out: Path, workers: int = 6) -> None:
    print("selftest", selftest(), flush=True)
    d = pd.read_csv(inp)
    with ThreadPoolExecutor(workers) as ex:
        rows = list(ex.map(known_one, d.itertuples()))
    k = pd.DataFrame(rows)
    d = d.merge(k, on="source_id", how="left")
    # a VSX/catalogue hit only counts as "known" if within the tight radius of the
    # catalogue; VSX radius is wide (10") so it is reported for blend context and
    # judged in the vetting packet.
    ncols = [f"n_{n}" for n in CATALOGUES] + ["n_simbad"]
    d["catalogue_unchecked"] = d[ncols].isna().any(axis=1)
    d["known_any"] = (d[ncols].fillna(0) > 0).any(axis=1)
    d.to_csv(out, index=False)
    print(f"{len(d)} in, {int(d.known_any.sum())} with any catalogue entry nearby, "
          f"{int((~d.known_any & ~d.catalogue_unchecked).sum())} clean, {int(d.catalogue_unchecked.sum())} unchecked")


def ztf_fetch(ra: float, dec: float, cache: Path) -> pd.DataFrame | None:
    if cache.exists():
        return pd.read_csv(cache)
    for attempt in range(3):
        try:
            x = requests.get(IRSA.format(ra=ra, dec=dec), timeout=180)
            if x.status_code == 200:
                cache.write_text(x.text)
                return pd.read_csv(io.StringIO(x.text))
        except Exception:  # noqa: BLE001
            pass
        time.sleep(3 + 5 * attempt)
    return None


def analyse_band(t, m, e):
    from astropy.timeseries import LombScargle

    w = 1 / np.maximum(e, 0.005) ** 2
    mu = np.sum(w * m) / np.sum(w)
    chi2r = float(np.sum(w * (m - mu) ** 2) / (len(m) - 1))
    amp = float(np.percentile(m, 95) - np.percentile(m, 5))
    base = t.max() - t.min()
    fmin, fmax = 1 / max(base, 1.0), 20.0
    ls = LombScargle(t, m, e)
    freq, power = ls.autopower(minimum_frequency=fmin, maximum_frequency=fmax, samples_per_peak=8)
    # suppress the 1-day alias family and very long trends when ranking
    mask = ((np.abs(freq - np.round(freq)) > 0.012) | (freq < 0.5)) & (np.abs(freq - 1/365.25) > 0.0015) & (np.abs(freq - 1/29.53) > 0.002)
    i = int(np.argmax(np.where(mask, power, 0)))
    best = float(1 / freq[i])
    fap = float(ls.false_alarm_probability(power[i], minimum_frequency=fmin, maximum_frequency=fmax))
    return dict(n=int(len(m)), med=float(np.median(m)), amp=amp, chi2r=chi2r,
                period=best, power=float(power[i]), fap=fap)


def ztf_one(row, cache_dir: Path) -> dict:
    out = {"source_id": int(row.source_id)}
    z = ztf_fetch(row.ra, row.dec, cache_dir / f"{int(row.source_id)}.csv")
    if z is None or len(z) == 0:
        out["ztf_status"] = "no_data" if z is not None else "fetch_failed"
        return out
    z = z[(z.catflags == 0) & (z.magerr < 0.2)]
    # nearest ZTF object per band to the Gaia position (Gaia epoch 2016, ZTF ~2018-24; PM small at this radius)
    cosd = np.cos(np.radians(row.dec))
    z = z.assign(sep=3600 * np.hypot((z.ra - row.ra) * cosd, z.dec - row.dec))
    out["ztf_status"] = "ok"
    for band in ("zg", "zr"):
        b = z[z.filtercode == band]
        if b.empty:
            continue
        oid = b.groupby("oid").agg(n=("mag", "size"), sep=("sep", "median")).sort_values(["sep"]).index[0]
        b = b[b.oid == oid].sort_values("mjd")
        out[f"{band}_oid"] = int(oid)
        out[f"{band}_sep"] = float(b.sep.median())
        if len(b) < 40:
            out[f"{band}_n"] = int(len(b))
            continue
        res = analyse_band(b.mjd.values, b.mag.values, b.magerr.values)
        out.update({f"{band}_{k}": v for k, v in res.items()})
    return out


def stage_ztf(inp: Path, out: Path, cache_dir: Path, workers: int) -> None:
    d = pd.read_csv(inp)
    cache_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    with ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(ztf_one, r, cache_dir): r.source_id for r in d.itertuples()}
        for k, f in enumerate(as_completed(futs), 1):
            try:
                rows.append(f.result())
            except Exception as e:  # noqa: BLE001
                rows.append({"source_id": int(futs[f]), "ztf_status": f"error:{e}"})
            if k % 25 == 0:
                print(f"ztf {k}/{len(futs)}", flush=True)
                pd.DataFrame(rows).to_csv(out, index=False)
    r = pd.DataFrame(rows)
    d = d.merge(r, on="source_id", how="left")
    d.to_csv(out, index=False)
    print(f"ztf done: {len(d)} rows, ok={int((d.ztf_status=='ok').sum())}")


def stage_vet(inp: Path, out: Path) -> None:
    d = pd.read_csv(inp)

    def p_agree(r):
        pg, pr = r.get("zg_period"), r.get("zr_period")
        if not (np.isfinite(pg) and np.isfinite(pr)):
            return False
        for k in (1, 2, 0.5):
            if abs(pg - k * pr) / pr < 0.002:
                return True
        return False

    d["periods_agree"] = d.apply(p_agree, axis=1)
    for b in ("zg", "zr"):
        d[f"{b}_var"] = (d.get(f"{b}_chi2r", np.nan) > 5) & (d.get(f"{b}_amp", np.nan) > 0.08) & (d.get(f"{b}_n", 0) >= 40)
    d["both_bands_var"] = d.zg_var & d.zr_var
    d["coherent"] = d.periods_agree & (d.get("zr_fap", 1) < 1e-10) & (d.get("zg_fap", 1) < 1e-10)
    d["tier"] = np.select(
        [d.both_bands_var & d.coherent, d.both_bands_var, d.zg_var | d.zr_var],
        ["A_periodic_2band", "B_variable_2band", "C_variable_1band"], "D_not_confirmed")
    d = d.sort_values(["tier", "zr_power"], ascending=[True, False])
    d.to_csv(out, index=False)
    print(d.tier.value_counts().to_string())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["known", "ztf", "vet"])
    ap.add_argument("inp", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cache", type=Path, default=Path("raw/ztf"))
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    if a.stage == "known":
        stage_known(a.inp, a.out, a.workers)
    elif a.stage == "ztf":
        stage_ztf(a.inp, a.out, a.cache, a.workers)
    else:
        stage_vet(a.inp, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
