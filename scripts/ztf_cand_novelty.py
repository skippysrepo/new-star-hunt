#!/usr/bin/env python3
"""Novelty gate for ZTF eclipse-scan candidates.

Usage: ztf_cand_novelty.py <scan.csv> <out.csv> [--min-score 15] [--workers 8] [--no-catalogues]

Stage 1: per-star Gaia DR4 sync cone (TAP upload is broken) -> nearest source within 2", its
  phot_variable_flag / best class / score, membership in vari_summary and
  vari_eclipsing_binary. Drops VARIABLE-flagged and vari-table sources.
Stage 2 (survivors only): the 15-catalogue VizieR set by batched multi-position cone, each
  request carrying the catalogue's control position (must return), then SIMBAD per star; a
  SIMBAD entry counts as prior art only with a variable object type. Survivors are
  'novel_targeted'. The all-catalogue sweep (allcat_cone.py) is the final gate.
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import new_variable_hunt as H  # noqa: E402


def gaia_cone(row: dict):
    """Nearest DR4 source within 2" with variability flag and vari-table membership (one sync query)."""
    from astroquery.gaia import Gaia

    ra, dec = row["ra"], row["dec"]
    q = f"""SELECT g.source_id, g.phot_g_mean_mag AS g, g.bp_rp, g.parallax, g.ruwe,
        g.phot_variable_flag AS vf, g.phot_variable_best_class AS vclass, g.phot_variable_score AS vscore,
        DISTANCE(POINT({ra},{dec}), POINT(g.ra,g.dec))*3600 AS gsep,
        vs.source_id AS vs_id, eb.source_id AS eb_id
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.vari_summary AS vs ON vs.source_id=g.source_id
        LEFT JOIN gaiadr4.vari_eclipsing_binary AS eb ON eb.source_id=g.source_id
        WHERE 1=CONTAINS(POINT(g.ra,g.dec), CIRCLE({ra},{dec},{2.0/3600}))"""
    for attempt in range(5):
        try:
            r = Gaia.launch_job(q).get_results().to_pandas()
            # ADQL here has no CASE; membership = joined id present
            r["in_varisum"] = r.vs_id.notna().astype(int)
            r["in_vari_eb"] = r.eb_id.notna().astype(int)
            r = r.drop(columns=["vs_id", "eb_id"])
            for col in r.columns:
                if r[col].dtype == object:
                    r[col] = r[col].astype(str)
            out = {"objectid": row["objectid"], "gaia_n2as": len(r), "gaia_status": "ok"}
            if len(r):
                out.update(r.sort_values("gsep").iloc[0].to_dict())
            return out
        except Exception:  # noqa: BLE001
            import time
            time.sleep(3 * (attempt + 1))
    return {"objectid": row["objectid"], "gaia_status": "failed"}


def _gaia_chunk(rows: list, rad: float = 2.0):
    """One sync query for up to ~40 positions (OR of circles); per-candidate nearest match in pandas."""
    from astroquery.gaia import Gaia

    r = rad / 3600
    w = " OR ".join(f"1=CONTAINS(POINT(g.ra,g.dec),CIRCLE({x['ra']},{x['dec']},{r}))" for x in rows)
    q = f"""SELECT g.source_id, g.ra AS g_ra, g.dec AS g_dec, g.phot_g_mean_mag AS g, g.bp_rp, g.parallax, g.ruwe,
        g.phot_variable_flag AS vf, g.phot_variable_best_class AS vclass, g.phot_variable_score AS vscore,
        vs.source_id AS vs_id, eb.source_id AS eb_id
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.vari_summary AS vs ON vs.source_id=g.source_id
        LEFT JOIN gaiadr4.vari_eclipsing_binary AS eb ON eb.source_id=g.source_id WHERE {w}"""
    for attempt in range(5):
        try:
            res = Gaia.launch_job(q).get_results().to_pandas()
            break
        except Exception:  # noqa: BLE001
            import time
            time.sleep(4 * (attempt + 1))
    else:
        return [{"objectid": x["objectid"], "gaia_status": "failed"} for x in rows]
    for col in res.columns:
        if res[col].dtype == object:
            res[col] = res[col].astype(str)
    out = []
    for x in rows:
        o = {"objectid": x["objectid"], "gaia_status": "ok", "gaia_n2as": 0}
        if len(res):
            dra = (res.g_ra - x["ra"] + 180) % 360 - 180
            sep = 3600 * np.hypot(dra * np.cos(np.radians(x["dec"])), res.g_dec - x["dec"])
            near = res.assign(gsep=sep)[sep < rad].sort_values("gsep")
            o["gaia_n2as"] = len(near)
            if len(near):
                # a ZTF source can blend several Gaia sources: any variable one within 2" is prior art
                isv = near.vs_id.astype(str).map(lambda v: v not in ("nan", "None", "<NA>", "--"))
                ise = near.eb_id.astype(str).map(lambda v: v not in ("nan", "None", "<NA>", "--"))
                b = near.iloc[0].drop(["vs_id", "eb_id"]).to_dict()
                b["in_varisum"] = int(isv.any())
                b["in_vari_eb"] = int(ise.any())
                b["vf_any_variable"] = int((near.vf == "VARIABLE").any())
                o.update(b)
        out.append(o)
    return out


def gaia_upload(c: pd.DataFrame, workers: int = 8, chunk: int = 40) -> pd.DataFrame:
    # Anonymous TAP uploads return HTTP 500 at the ESA archive (Dec 2026); a sync query with an OR of
    # 40 small circles costs about the same as one cone (7 s), so batch that way.
    recs = c[["objectid", "ra", "dec"]].to_dict(orient="records")
    chunks = [recs[i:i + chunk] for i in range(0, len(recs), chunk)]
    with ThreadPoolExecutor(workers) as ex:
        return pd.DataFrame([o for part in ex.map(_gaia_chunk, chunks) for o in part])


# SIMBAD object types that count as prior variability knowledge (incl. candidates).
SIMBAD_VAR = {"V*", "V*?", "EB*", "EB?", "Pu*", "RR*", "RR?", "Ce*", "Ce?", "cC*", "dS*", "LP*", "LP?", "Mi*", "Mi?",
              "Ro*", "Ro?", "BY*", "BY?", "RS*", "RS?", "Er*", "Ir*", "Or*", "El*", "El?", "SX*", "gD*", "a2*", "bC*",
              "sv*", "WV*", "ZZ*", "CV*", "CV?", "No*", "XB*", "Sy*", "Fl*", "RV*", "RV?", "S*", "Ae*", "TT*", "TT?",
              "BL*", "WU*", "Al*", "Psr", "HXB", "LXB", "HB*", "BS*", "EmO", "Y*O", "Y*?", "PM*?"}


def batch_known(c: pd.DataFrame, chunk: int = 400) -> pd.DataFrame:
    """15 targeted VizieR catalogues by multi-position cone (one request per catalogue per chunk).
    Every request also carries the catalogue's own control position, which must come back."""
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    v = Vizier(vizier_server="vizier.cfa.harvard.edu", row_limit=-1, columns=["_RAJ2000", "_DEJ2000"], timeout=300)
    res = pd.DataFrame({"objectid": c.objectid.values})
    for name, (src, rad, cra, cdec) in H.CATALOGUES.items():
        counts = np.full(len(c), np.nan)
        for i in range(0, len(c), chunk):
            part = c.iloc[i:i + chunk]
            ra = np.r_[part.ra.values, cra]
            de = np.r_[part.dec.values, cdec]
            for attempt in range(3):
                try:
                    r = v.query_region(SkyCoord(ra, de, unit="deg"), radius=rad * u.arcsec,
                                       catalog=src)
                    # VizieR's _q index does not map 1:1 to the input list in multi-position mode,
                    # so match returned rows back to the inputs by separation.
                    if len(r):
                        cr = np.concatenate([np.asarray(r[k]["_RAJ2000"], float) for k in r.keys()])
                        cd = np.concatenate([np.asarray(r[k]["_DEJ2000"], float) for k in r.keys()])
                    else:
                        cr = cd = np.array([])
                    sep = 3600 * np.hypot(((cr[None, :] - ra[:, None] + 180) % 360 - 180) * np.cos(np.radians(de[:, None])),
                                          cd[None, :] - de[:, None]) if cr.size else np.zeros((len(ra), 0))
                    cnt = (sep <= rad * 1.001).sum(1)
                    if cnt[-1] == 0:  # control row missing: query is not trustworthy
                        raise RuntimeError(f"{name}: control row missing")
                    counts[i:i + len(part)] = cnt[:-1]
                    break
                except Exception as e:  # noqa: BLE001
                    err = e
                    import time
                    time.sleep(3 + 5 * attempt)
            else:
                # batch failed (large catalogues time out at the gateway): per-star cones for this chunk,
                # after a single-position control query succeeds
                ctl = H.viz_cone(src, cra, cdec, max(rad, 5.0))
                if ctl and ctl[0]:
                    with ThreadPoolExecutor(8) as ex:
                        rr = list(ex.map(lambda xy: H.viz_cone(src, xy[0], xy[1], rad), zip(part.ra, part.dec)))
                    counts[i:i + len(part)] = [np.nan if x is None else x[0] for x in rr]
                    print(f"  {name} chunk {i}: batch failed ({str(err)[:60]}), per-star fallback used", flush=True)
                else:
                    print(f"  {name} chunk {i} failed: {str(err)[:120]}", flush=True)
        res[f"n_{name}"] = counts
    return res


def simbad_var(row: dict) -> dict:
    r = H.simbad_cone(row["ra"], row["dec"], 3.0)
    if r is None:
        return {"objectid": row["objectid"], "n_simbad_any": np.nan, "simbad_var": np.nan}
    otypes = [ln.split("\t")[1].strip().strip('"') for ln in r[1] if len(ln.split("\t")) > 1]
    return {"objectid": row["objectid"], "n_simbad_any": r[0], "simbad_hit": " | ".join(r[1])[:300],
            "simbad_var": int(any(o in SIMBAD_VAR for o in otypes))}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--min-score", type=float, default=15)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--no-catalogues", action="store_true")
    a = ap.parse_args(argv)
    d = pd.read_csv(a.inp)
    d = d[d.score >= a.min_score].drop_duplicates("objectid")
    # same star scanned in overlapping fields: keep highest score per 2" group
    d = d.sort_values("score", ascending=False)
    key = (np.round(d.ra * np.cos(np.radians(d.dec)) * 1800).astype(int).astype(str) + "_" +
           np.round(d.dec * 1800).astype(int).astype(str))
    d = d.assign(poskey=key).drop_duplicates("poskey")
    print(len(d), "candidates after score cut and position dedup", flush=True)
    g = gaia_upload(d, a.workers)
    d = d.merge(g, on="objectid", how="left")
    for col in ("vf", "source_id", "in_varisum", "in_vari_eb", "vf_any_variable"):
        if col not in d:  # every Gaia chunk failed
            d[col] = np.nan
    d["gaia_known"] = (d.vf == "VARIABLE") | (d.vf_any_variable == 1) | (d.in_varisum == 1) | (d.in_vari_eb == 1)
    d["gaia_failed"] = d.gaia_status != "ok"
    d["gaia_missing"] = d.source_id.isna() | d.gaia_failed
    print("Gaia DR4: known", int(d.gaia_known.sum()), "query failed", int(d.gaia_failed.sum()),
          "no source", int((d.source_id.isna() & ~d.gaia_failed).sum()),
          "not flagged", int((~d.gaia_known & ~d.gaia_missing).sum()), flush=True)
    surv = d[~d.gaia_known & ~d.gaia_missing]
    if not a.no_catalogues and len(surv):
        kr = batch_known(surv)
        d = d.merge(kr, on="objectid", how="left")
        nc = [f"n_{n}" for n in H.CATALOGUES]
        d["cat_known"] = (d[nc].fillna(0) > 0).any(axis=1)
        s2 = d[~d.gaia_known & ~d.gaia_missing & ~d.cat_known]
        with ThreadPoolExecutor(a.workers) as ex:
            sr = pd.DataFrame(list(ex.map(simbad_var, s2.to_dict(orient="records"))))
        if len(sr):
            d = d.merge(sr, on="objectid", how="left")
            d["cat_known"] |= d.simbad_var.fillna(0) > 0
            nc = nc + ["simbad_var"]
        d["cat_failed"] = d[nc].isna().any(axis=1) & ~d.gaia_known & ~d.gaia_missing & ~d.cat_known
        d["novel_targeted"] = ~d.gaia_known & ~d.gaia_missing & ~d.cat_known & ~d.cat_failed
        print("catalogue-known", int(d.cat_known.sum()), "failed", int(d.cat_failed.sum()),
              "NOVEL (targeted)", int(d.novel_targeted.sum()), flush=True)
    d.to_csv(a.out, index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
