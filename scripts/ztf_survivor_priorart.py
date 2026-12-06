#!/usr/bin/env python3
"""Prior-art checks on the consistent survivors of one ZTF field (pipeline step 5, minus allcat_batch).

Usage: ztf_survivor_priorart.py <nov.csv> <consistency.csv> <outprefix> [--hunt-dir DIR]

Writes:
  <outprefix>_pos.csv         label, ra, dec of every consistent survivor plus two positive controls
                              (feed it to allcat_batch.py; the controls must hit J/ApJS/279/50 and B/vsx)
  <outprefix>_simbad90.csv    every SIMBAD object within 90" (Harvard TAP mirror, one upload query)
  <outprefix>_neighbour_periods.csv  VSX / Gaia DR3 EB / Gaia DR3 variable neighbours within 120" and any
                              neighbour period matching the candidate's at 1/3, 1/2, 1, 2 or 3x within 1 %
  <outprefix>_flags.csv       per survivor: SIMBAD variable otype within 10", TOI / Meads EB within 30",
                              neighbour period match. A survivor with any flag is not a discovery claim
                              until the flagged rows are read by hand.
"""
from __future__ import annotations

import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIMBAD = "https://simbad.harvard.edu/simbad/sim-tap/sync"
CONTROLS = [("CTRL_TIC219433150", 204.73399353, 72.81203461), ("CTRL_VSX", 117.06968, 35.1584)]
VAR_OTYPES = {"EB*", "EB", "EB?", "V*", "V*?", "Ro*", "RR*", "Ce*", "dS*", "LP*", "Mi*", "sr*", "Ir*", "Er*",
              "BY*", "RS*", "El*", "SB*", "Pu*", "cC*", "gD*", "Or*", "TT*", "Ae*", "CV*", "No*", "Be*", "WR*",
              "HB*", "Al*", "RR?", "LP?", "Ce?", "BY?", "RS?", "TT?", "Ae?", "Be?", "CV?", "Pu?", "Ir?", "Or?",
              "Ro?", "dS?", "El?", "SB?", "gD?", "sv?", "s*b", "bC*", "WV*", "ZZ*", "RV*", "Sy*", "XB*"}
HARMONICS = (1 / 3, 0.5, 1, 2, 3)


def survivors(nov: pd.DataFrame, cons: pd.DataFrame) -> pd.DataFrame:
    keep = ["objectid", "status", "indep_other_field"] + [c for c in cons if c.startswith("eph_period")]
    d = nov.merge(cons[keep], on="objectid")
    return d[d.status == "consistent"].reset_index(drop=True)


def positions(d: pd.DataFrame) -> pd.DataFrame:
    p = pd.DataFrame({"label": d.objectid.astype("int64").astype(str), "ra": d.ra, "dec": d.dec})
    return pd.concat([p, pd.DataFrame(CONTROLS, columns=["label", "ra", "dec"])], ignore_index=True)


def simbad90(p: pd.DataFrame) -> pd.DataFrame:
    up = "\n".join(["lab,ra,dec"] + [f"S{r.label},{r.ra},{r.dec}" for r in p.itertuples()])
    q = ("SELECT t.lab, b.main_id, b.otype, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',t.ra,t.dec))*3600 AS sep "
         "FROM basic AS b JOIN TAP_UPLOAD.t AS t ON 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',t.ra,t.dec,0.025))")
    x = requests.post(SIMBAD, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q,
                                    "UPLOAD": "t,param:t"}, files={"t": ("t.csv", up)}, timeout=300)
    x.raise_for_status()
    s = pd.read_csv(io.StringIO(x.text))
    s["lab"] = s.lab.astype(str).str[1:]
    return s


def period_matches(periods, neighbours, tol=0.01) -> list[str]:
    """Neighbour (src, name, type, period, sep) rows whose period is a small harmonic of a candidate period."""
    out = []
    for src, name, typ, per, sep in neighbours:
        if not np.isfinite(per):
            continue
        for p0 in periods:
            out += [f"{src} {name} {typ} P={per:.4f} sep={sep:.1f}\" ratio {k:.3g}"
                    for k in HARMONICS if abs(per / (p0 * k) - 1) < tol]
    return out


def _viz_rows(cat, ra, dec, rad, cols):
    x = requests.get(VIZ, params={"-source": cat, "-c": f"{ra} {dec:+}", "-c.rs": rad, "-out": cols,
                                  "-out.add": "_r", "-out.max": 50, "-oc.form": "d"}, timeout=120).text
    rows = [ln.split("\t") for ln in x.splitlines() if ln and not ln.startswith("#")]
    return [r for r in rows if r and r[0].strip()[:1].isdigit()]


def _float(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return np.nan


def neighbours(ra, dec, rad=120):
    nb = [("VSX", r[1].strip(), r[2].strip(), _float(r[3]) if len(r) > 3 else np.nan, float(r[0]))
          for r in _viz_rows("B/vsx/vsx", ra, dec, rad, "Name Type Period")]
    for r in _viz_rows("I/358/veb", ra, dec, rad, "Source Freq"):
        f = _float(r[2]) if len(r) > 2 else np.nan
        if f > 0:
            nb.append(("GaiaEB", r[1].strip(), "EB", 1 / f, float(r[0])))
    nb += [("GaiaVar", r[1].strip(), r[2].strip() if len(r) > 2 else "", np.nan, float(r[0]))
           for r in _viz_rows("I/358/vst", ra, dec, rad, "Source Class")]
    return nb


def neighbour_table(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for r in d.itertuples():
        per = [r.period] + ([r.eph_period] if pd.notna(getattr(r, "eph_period", np.nan)) else [])
        nb = neighbours(r.ra, r.dec)
        desc = "; ".join(f"{a}:{b}:{c}:{e:.0f}\"" + (f":P{p:.3f}" if np.isfinite(p) else "") for a, b, c, p, e in nb)
        rows.append(dict(objectid=r.objectid, period=r.period, eph_period=getattr(r, "eph_period", np.nan),
                         n_nb=len(nb), nb=desc[:300], period_match="; ".join(period_matches(per, nb))))
    return pd.DataFrame(rows)


def sky_matches(p: pd.DataFrame, hunt: Path, rad=30.0) -> pd.Series:
    """TOI and Meads EB matches within rad arcsec, by label."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    P = SkyCoord(p.ra.values * u.deg, p.dec.values * u.deg)
    toi = pd.read_csv(hunt / "raw/ref/toi.csv", comment="#")
    me = pd.read_csv(hunt / "raw/ref/meads_catalogue.csv")
    out = pd.Series("", index=p.label.values)
    for name, C in (("TOI", SkyCoord(toi.RA.values, toi.Dec.values, unit=(u.hourangle, u.deg))),
                    ("Meads", SkyCoord(list(me.position_j2000), unit=(u.hourangle, u.deg)))):
        _, sep, _ = P.match_to_catalog_sky(C)
        hit = sep.arcsec < rad
        out[hit] = out[hit] + [f"{name} {s:.1f}\" " for s in sep.arcsec[hit]]
    return out


def flags(p: pd.DataFrame, s: pd.DataFrame, nbt: pd.DataFrame, sky: pd.Series) -> pd.DataFrame:
    near = s[(s.sep < 10) & s.otype.isin(VAR_OTYPES)]
    var10 = {lab: "; ".join(f"{m} [{o}] {x:.1f}\"" for m, o, x in zip(g.main_id, g.otype, g.sep))
             for lab, g in near.groupby("lab")}
    f = pd.DataFrame({"label": p.label})
    f["simbad_var10"] = f.label.map(var10).fillna("")
    f["toi_meads"] = f.label.map(sky).fillna("").str.strip()
    pm = dict(zip(nbt.objectid.astype("int64").astype(str), nbt.period_match.fillna("")))
    f["neighbour_period_match"] = f.label.map(pm).fillna("")
    f["clean"] = (f[["simbad_var10", "toi_meads", "neighbour_period_match"]] == "").all(axis=1)
    return f


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("nov")
    ap.add_argument("consistency")
    ap.add_argument("outprefix")
    ap.add_argument("--hunt-dir", type=Path, default=Path("."))
    a = ap.parse_args(argv)
    d = survivors(pd.read_csv(a.nov), pd.read_csv(a.consistency))
    p = positions(d)
    p.to_csv(f"{a.outprefix}_pos.csv", index=False)
    s = simbad90(p)
    s.to_csv(f"{a.outprefix}_simbad90.csv", index=False)
    nbt = neighbour_table(d)
    nbt.to_csv(f"{a.outprefix}_neighbour_periods.csv", index=False)
    f = flags(p[~p.label.str.startswith("CTRL")], s, nbt, sky_matches(p, a.hunt_dir))
    f.to_csv(f"{a.outprefix}_flags.csv", index=False)
    ctrl = s[s.lab.str.startswith("CTRL") & (s.sep < 3)]
    print(f"{len(d)} consistent survivors; SIMBAD control rows within 3\": {len(ctrl)}; clean: {int(f.clean.sum())}")
    print(f[~f.clean].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
