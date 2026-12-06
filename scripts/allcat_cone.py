#!/usr/bin/env python3
"""Cone-search every VizieR catalogue in a JSON list at one or more positions.

Usage: allcat_cone.py <catalogs.json> <out.csv> ra,dec[,label] [ra,dec[,label] ...] [--rad 10] [--workers 16]
Writes one row per (position, catalogue) with n rows (None = query failed).
"""
import argparse, json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import new_variable_hunt as H  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("cats"); ap.add_argument("out"); ap.add_argument("pos", nargs="+")
ap.add_argument("--rad", type=float, default=10); ap.add_argument("--workers", type=int, default=16)
a = ap.parse_args()
cats = json.load(open(a.cats))
jobs = []
for p in a.pos:
    f = p.split(","); jobs += [(float(f[0]), float(f[1]), f[2] if len(f) > 2 else p, c) for c in cats]
def q(j):
    ra, dec, lab, c = j
    r = H.viz_cone(c, ra, dec, a.rad)
    return dict(label=lab, cat=c, n=None if r is None else r[0], desc=cats[c])
with ThreadPoolExecutor(a.workers) as ex:
    rows = list(ex.map(q, jobs))
d = pd.DataFrame(rows); d.to_csv(a.out, index=False)
for lab, g in d.groupby("label"):
    print(lab, "queried", len(g), "failed", int(g.n.isna().sum()), "with rows", int((g.n.fillna(0) > 0).sum()))
    print(g[g.n.fillna(0) > 0][["cat", "n", "desc"]].to_string(index=False))
