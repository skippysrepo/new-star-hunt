#!/usr/bin/env python3
"""Cone-search every VizieR catalogue in a JSON list at many positions, one request per catalogue.

Usage: allcat_batch.py <catalogs.json> <positions.csv> <out.csv> [--rad 10] [--workers 16] [--chunk 200]

positions.csv needs columns label, ra, dec. One POST to VizieR asu-tsv per catalogue carries the whole
position list (`-c=<<====L ... ====L`), so 2,848 catalogues x N stars cost 2,848 requests instead of
2,848 x N. Returned rows are matched back to the inputs by separation (the response is not reliably
ordered per position). A failed request (HTTP error, exception, or a VizieR `#INFO Error` line, which
comes with HTTP 200) is recorded as n = NaN for every position, never as 0.
Writes long format: label, cat, n, desc; prints per-label hits.
"""
from __future__ import annotations

import argparse
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NUM = re.compile(r"^\s*(-?\d+\.\d+)\t\s*([-+]?\d+\.\d+)\s*$")


def query(cat: str, ra: np.ndarray, dec: np.ndarray, rad: float):
    body = "\n".join([f"-source={cat}", f"-c.rs={rad}", "-out.max=unlimited", "-out=_RAJ2000 _DEJ2000",
                      "-oc.form=d", "-c=<<====L"] + [f"{r:.6f} {d:+.6f}" for r, d in zip(ra, dec)] + ["====L"])
    for attempt in range(3):
        try:
            x = requests.post(URL, data=body.encode(), timeout=300)
            if x.status_code != 200:
                raise RuntimeError(f"HTTP {x.status_code}")
            if any(ln.startswith("#INFO") and "Error" in ln for ln in x.text.splitlines()):
                raise RuntimeError("VizieR error")
            pts = [m.groups() for m in map(NUM.match, x.text.splitlines()) if m]
            cr = np.array([float(a) for a, _ in pts])
            cd = np.array([float(b) for _, b in pts])
            if not cr.size:
                return np.zeros(len(ra), int)
            sep = 3600 * np.hypot(((cr[None, :] - ra[:, None] + 180) % 360 - 180) * np.cos(np.radians(dec[:, None])),
                                  cd[None, :] - dec[:, None])
            return (sep <= rad * 1.001).sum(1)
        except Exception:  # noqa: BLE001
            time.sleep(3 + 5 * attempt)
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cats")
    ap.add_argument("positions")
    ap.add_argument("out")
    ap.add_argument("--rad", type=float, default=10)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--chunk", type=int, default=200)
    a = ap.parse_args(argv)
    cats = json.load(open(a.cats))
    p = pd.read_csv(a.positions)
    ra, dec = p.ra.values.astype(float), p.dec.values.astype(float)
    jobs = [(c, i) for c in cats for i in range(0, len(p), a.chunk)]

    def run(job):
        c, i = job
        n = query(c, ra[i:i + a.chunk], dec[i:i + a.chunk], a.rad)
        return c, i, n

    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        for k, (c, i, n) in enumerate(ex.map(run, jobs), 1):
            for j, lab in enumerate(p.label.values[i:i + a.chunk]):
                rows.append(dict(label=lab, cat=c, n=np.nan if n is None else int(n[j]), desc=cats[c]))
            if k % 250 == 0:
                print(f"{k}/{len(jobs)} requests, {time.time() - t0:.0f}s", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(a.out, index=False)
    print("catalogue requests failed:", int(d.groupby("cat").n.apply(lambda s: s.isna().all()).sum()), "of", len(cats))
    for lab, g in d.groupby("label", sort=False):
        hit = g[g.n.fillna(0) > 0]
        print(lab, "with rows", len(hit), ":", "; ".join(f"{r.cat} ({int(r.n)})" for r in hit.itertuples())[:400])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
