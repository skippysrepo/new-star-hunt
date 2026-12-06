#!/usr/bin/env python3
"""Scan ZTF DR23 bulk light-curve parquet files for detached eclipsing binaries.

Usage: ztf_eclipse_scan.py <file.parquet> [more.parquet ...] --out cands.csv [--workers N]

Detached EBs spend 1-5 % of the time in eclipse. Surveys that classify by
overall scatter or by Lomb-Scargle periodograms (Gaia vari, ZTF periodic
catalogues) are least complete for them, so this scanner looks for the
eclipse signature directly:

 1. clean points: catflags == 0, magerr < 0.25; drop exposures where an
    anomalous fraction of the file's stars are faint (bad-epoch mask);
 2. per star (>= 150 clean epochs, 12.5 < median mag < 19): robust sigma;
    dip points are > max(4 sigma_tot, 0.06 mag) fainter than the median;
    require >= 6 dip points on >= 4 distinct nights, dip fraction <= 8 %,
    and few bright outliers (brightening noise / flares) relative to dips;
 3. period search on the dip times only: on a frequency grid fine enough for
    the 6-year baseline (1/0.3 d to 1/60 d), count dips falling inside the
    best phase window of width q; keep the top frequencies;
 4. for each top frequency and its sub-harmonics f/2, f/3, f/4: fine frequency
    and eclipse centre by maximum phase coherence of the per-night deepest dip
    times; window width (0.004-0.03 in phase) and the harmonic by the full
    light-curve score = (in-window mean depth) / (sigma / sqrt(n_in)).
Writes one row per candidate star with the best ephemeris and diagnostics.
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd


# hmjd is heliocentric, so one exposure spreads over a few seconds across a quadrant: key exposures to
# 1e-3 d (86 s; ZTF revisits of a field are minutes apart), not 1e-5 d, or the mask fragments.
EPOCH_DEC = 3
COLS = ["objectid", "objra", "objdec", "nepochs", "hmjd", "mag", "magerr", "catflags"]


def iter_stars(path: str, batch_size: int = 5000, min_epochs: int = 150):
    """Stream a bulk light-curve file in batches of stars as flat arrays (no per-star Python objects).

    Dense-field quadrant files hold ~3 GB of points; converting them whole to pandas list columns takes
    ~4x the file size per worker and ran a 25 GB machine out of memory; streamed in 5000-star batches a
    worker peaks near 1 GB on the largest (1.4 GB) quadrant file. Yields
    (objectid, ra, dec, offsets, t, m, e, f) per batch, star i owning points offsets[i]:offsets[i+1]."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    # buffered stream reads: each file is one row group, and an unbuffered read holds whole column chunks
    pf = pq.ParquetFile(path, buffer_size=1 << 24, pre_buffer=False)
    for b in pf.iter_batches(batch_size=batch_size, columns=COLS):
        keep = np.nonzero(b.column("nepochs").to_numpy(zero_copy_only=False) >= min_epochs)[0]
        if not len(keep):
            continue
        b = b.take(pa.array(keep))
        lst = b.column("hmjd")
        off = np.concatenate([[0], np.cumsum(pc.list_value_length(lst).to_numpy(zero_copy_only=False))])
        flat = [b.column(c).flatten().to_numpy(zero_copy_only=False) for c in ("hmjd", "mag", "magerr", "catflags")]
        if any(len(x) != off[-1] for x in flat):
            raise ValueError(f"{path}: list columns of unequal length")
        yield (b.column("objectid").to_numpy(zero_copy_only=False), b.column("objra").to_numpy(zero_copy_only=False),
               b.column("objdec").to_numpy(zero_copy_only=False), off, *flat)


def bad_epoch_mask(path: str) -> set:
    """Exposure times where > 3x the typical fraction of the file's stars dip (streamed, per-epoch counts)."""
    tot = None
    for _, _, _, off, t, m, e, f in iter_stars(path):
        owner = np.repeat(np.arange(len(off) - 1), np.diff(off))
        ok = (f == 0) & (e < 0.25)
        med = pd.Series(m[ok]).groupby(owner[ok]).median()
        dm = m[ok] - med.reindex(owner[ok]).values
        s = pd.DataFrame({"t": np.round(t[ok], EPOCH_DEC), "dip": dm > np.maximum(4 * e[ok], 0.06)})
        g = s.groupby("t").dip.agg(["sum", "size"])
        tot = g if tot is None else tot.add(g, fill_value=0)
    if tot is None:
        return set()
    tot = tot[tot["size"] >= 50]
    if tot.empty:
        return set()
    frac = tot["sum"] / tot["size"]
    base = np.median(frac)
    return set(frac.index[frac > max(3 * base, 0.01)])


def dip_period_search(td, base, pmin=0.3, pmax=60.0, q=0.012, ntop=8, nshort=40):
    """Period search on dip times only.

    Stage 1 (O(k) per frequency): phase coherence R(f) = |mean exp(2 pi i f t_d)| of the dip
    times, also at 2f (two equal eclipses per cycle). Stage 2: exact count of dips in the best
    phase window of width q for the top `nshort` frequencies (+- 2 grid steps).
    """
    fmin, fmax = 1 / pmax, 1 / pmin
    df = q / base / 3
    freqs = np.arange(fmin, fmax, df)
    tt = (td - td[0]).astype(np.float64)
    R = np.empty(freqs.size, np.float32)
    for s in range(0, freqs.size, 100000):
        fr = freqs[s:s + 100000]
        ang = 2 * np.pi * np.outer(fr, tt)
        R[s:s + fr.size] = np.hypot(np.cos(ang).mean(1), np.sin(ang).mean(1))
    order = np.argsort(R)[::-1]
    cand, seen = [], []
    for i in order:
        if any(abs(i - j) < 10 for j in seen):
            continue
        seen.append(i)
        cand.append(i)
        if len(cand) >= nshort:
            break
    k = tt.size
    scored = []
    for i in cand:
        best = (0, freqs[i])
        for j in range(max(i - 2, 0), min(i + 3, freqs.size)):
            ph = np.sort((freqs[j] * tt) % 1.0)
            ph2 = np.concatenate([ph, ph + 1])
            c = int(max(np.searchsorted(ph2, ph[m] + q) - m for m in range(k)))
            if c > best[0]:
                best = (c, freqs[j])
        scored.append((best[1], best[0]))
    scored.sort(key=lambda x: -x[1])
    return scored[:ntop]


def refine(t, m, sig, dipmask, f0, base, td, q=0.012):
    """Fine frequency and eclipse centre from the dip times; window width from the full light curve.

    Choosing the frequency by the full-light-curve depth score alone is degenerate: a slightly wrong
    period with a wide window still holds the eclipse points of one band/field sample and scores as
    high as the true ephemeris, then fails in other samples. The phase coherence R of the per-night
    deepest dip times peaks sharply at the true ephemeris, so it picks frequency and centre."""
    df = q / base / 3
    fs = np.arange(f0 - 4 * df, f0 + 4 * df, df / 8)
    tt = td - t[0]
    z = np.exp(2j * np.pi * np.outer(fs, tt)).mean(1)
    R = np.abs(z)
    best = None
    for k in np.argsort(R)[::-1][:3]:
        f = fs[k]
        # robust centre: one outlying dip night drags a circular mean by ~0.01 in phase (0.2 d at
        # P = 17 d), so re-centre on the median offset of the dip times near the mean, twice
        c = (np.angle(z[k]) / (2 * np.pi)) % 1.0
        pdp = (tt * f) % 1.0
        for _ in range(2):
            off = (pdp - c + 0.5) % 1.0 - 0.5
            near = np.abs(off) < 0.05
            if near.sum() >= 3:
                c = (c + np.median(off[near])) % 1.0
        ph = ((t - t[0]) * f) % 1.0
        d = (ph - c + 0.5) % 1.0 - 0.5
        for w in (0.004, 0.006, 0.008, 0.012, 0.02, 0.03):
            inw = np.abs(d) < w / 2
            n_in = int(inw.sum())
            if n_in < 5:
                continue
            frac_dips = dipmask[inw].sum() / max(dipmask.sum(), 1)
            depth = float(np.mean(m[inw]))
            score = depth / (sig / np.sqrt(n_in))
            if best is None or score > best["score"]:
                best = dict(freq=f, period=1 / f, center=c, width=w, n_in=n_in, score=float(score), dip_R=float(R[k]),
                            depth_in=depth, median_in=float(np.median(m[inw])), frac_dips_in=float(frac_dips),
                            nights_in=int(np.unique(np.floor(t[inw])).size))
    return best


def _select_dips(t, m, e, f, bad):
    """Good points and dip statistics, or None when the star cannot carry an eclipse search."""
    ok = (f == 0) & (e < 0.25)
    if bad:
        ok &= ~np.isin(np.round(t, EPOCH_DEC), list(bad))
    t, m, e = t[ok], m[ok], e[ok]
    if t.size < 150:
        return None
    med = np.median(m)
    if not (12.5 < med < 19.0):
        return None
    dm = m - med
    sig = 1.4826 * np.median(np.abs(dm))
    thr = np.maximum(4 * np.sqrt(sig ** 2 + e ** 2), 0.06)
    dip = dm > thr
    nd = int(dip.sum())
    if nd < 6 or nd > 0.08 * t.size or (-dm > thr).sum() > max(2, nd / 3):
        return None
    nights = np.unique(np.floor(t[dip])).size
    if nights < 4:
        return None
    return t, dm, med, sig, dip, nd, nights


def _best_ephemeris(t, dm, sig, dip):
    """Dip-time period search, then refine each top frequency and its sub-harmonics.

    Dip times stay coherent at every integer multiple of the true frequency, so sub-harmonics are
    tried too; the full light curve penalises a wrong harmonic (in-window points at normal brightness
    dilute the mean depth)."""
    base = t.max() - t.min()
    tdip, mdip = t[dip], dm[dip]
    night = np.floor(tdip)
    td = np.array([tdip[night == n][np.argmax(mdip[night == n])] for n in np.unique(night)])
    best, tried = None, []
    for f0, c in dip_period_search(td, base):
        for div in (1, 2, 3, 4):
            f1 = f0 / div
            if f1 < 1 / 60.0 or any(abs(f1 / x - 1) < 1e-4 for x in tried):
                continue
            tried.append(f1)
            r = refine(t, dm, max(sig, 0.005), dip, f1, base, td)
            if r and (best is None or r["score"] > best["score"] * 1.02):
                best = r
                best["dip_count_top"] = c
    return best


def _p2_test(best, t, dm, sig):
    """Equal primary and secondary eclipses fold onto one window at P/2 and score sqrt(2) higher than at
    the true P: fold at 2P and compare the two windows; switch when their depths differ by >= 5 sigma."""
    s_ = max(sig, 0.005)
    f2 = best["freq"] / 2
    ph2 = ((t - t[0]) * f2) % 1.0
    win = []
    for c2 in (best["center"] / 2, best["center"] / 2 + 0.5):
        w2 = np.abs((ph2 - c2 + 0.5) % 1.0 - 0.5) < best["width"] / 4
        win.append((c2 % 1.0, int(w2.sum()), float(np.mean(dm[w2])) if w2.sum() else np.nan))
    p2 = dict(p2_depth_a=win[0][2], p2_depth_b=win[1][2], p2_diff_sig=np.nan, period_doubled=False)
    if min(win[0][1], win[1][1]) >= 3:
        p2["p2_diff_sig"] = float(abs(win[0][2] - win[1][2]) / (s_ * np.sqrt(1 / win[0][1] + 1 / win[1][1])))
        if p2["p2_diff_sig"] >= 5:  # 3 sigma flipped real EBs on red noise; 0.4/0.3 mag pairs score ~9
            c2, n2, d2 = max(win, key=lambda x: x[2])
            best = dict(best, freq=f2, period=1 / f2, center=c2, width=best["width"] / 2, n_in=n2, depth_in=d2,
                        score=float(d2 / (s_ / np.sqrt(n2))))
            p2["period_doubled"] = True
    best.update(p2)
    return best


def _secondary(d, dm, sig, width):
    """Best eclipse-width window outside the primary: (phase, snr, depth) or None."""
    sec = None
    for c2 in np.arange(0.05, 0.96, 0.01):
        w2 = np.abs((d - c2 + 0.5) % 1.0 - 0.5) < width / 2
        if w2.sum() >= 5:
            v = float(np.mean(dm[w2]) / (max(sig, 0.005) / np.sqrt(w2.sum())))
            if sec is None or v > sec[1]:
                sec = (c2, v, float(np.mean(dm[w2])))
    return sec


def scan_star(oid, ra, dec, t, m, e, f, bad):
    sel = _select_dips(t, m, e, f, bad)
    if sel is None:
        return None
    t, dm, med, sig, dip, nd, nights = sel
    best = _best_ephemeris(t, dm, sig, dip)
    if best is None:
        return None
    best = _p2_test(best, t, dm, sig)
    ph = ((t - t[0]) * best["freq"]) % 1.0
    d = (ph - best["center"] + 0.5) % 1.0 - 0.5
    out_dips = int((dip & ~(np.abs(d) < best["width"] / 2)).sum())
    sec = _secondary(d, dm, sig, best["width"])
    return dict(objectid=int(oid), ra=float(ra), dec=float(dec), n=int(t.size), mag=float(med), sig=float(sig),
                n_dips=nd, dip_nights=int(nights),
                dip_night_list=";".join(str(int(x)) for x in np.unique(np.floor(t[dip]))), max_dip=float(dm.max()), out_dips=out_dips,
                t0_hmjd=float(t[0] + best["center"] / best["freq"]), **best,
                sec_phase=sec[0] if sec else np.nan, sec_snr=sec[1] if sec else np.nan, sec_depth=sec[2] if sec else np.nan)


def scan_file(path: str):
    """Two streamed passes: per-epoch dip statistics for the bad-epoch mask, then the per-star scan."""
    bad = bad_epoch_mask(path)
    out, n = [], 0
    for oid, ra, dec, off, t, m, e, f in iter_stars(path):
        n += len(oid)
        for i in range(len(oid)):
            sl = slice(off[i], off[i + 1])
            try:
                x = scan_star(int(oid[i]), float(ra[i]), float(dec[i]), t[sl], m[sl].astype(float),
                              e[sl].astype(float), f[sl], bad)
            except Exception:  # noqa: BLE001
                x = None
            if x:
                x["file"] = path.rsplit("/", 1)[-1]
                x["n_bad_epochs"] = len(bad)
                out.append(x)
    return out, n


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    rows, nstar = [], 0
    with ProcessPoolExecutor(a.workers) as ex:
        for k, res in enumerate(ex.map(scan_file, a.files), 1):
            if res:
                rows += res[0]
                nstar += res[1]
            print(f"{k}/{len(a.files)} files, {nstar} stars scanned, {len(rows)} candidates", flush=True)
    out = pd.DataFrame(rows)
    if len(out):
        out = flag_shared_nights(out)
    out.to_csv(a.out, index=False)
    return 0


def flag_shared_nights(d: pd.DataFrame) -> pd.DataFrame:
    """Quadrant systematics make several stars in one file dip on the same nights.
    shared_frac = fraction of a star's dip nights on which >= 3 other candidates in
    the same file also dip. Real eclipses are uncorrelated between stars."""
    shared = []
    for f, g in d.groupby("file"):
        nights = {i: set(map(int, str(x).split(";"))) if isinstance(x, str) and x else set()
                  for i, x in zip(g.index, g.dip_night_list)}
        cnt = {}
        for v in nights.values():
            for n in v:
                cnt[n] = cnt.get(n, 0) + 1
        for i, v in nights.items():
            shared.append((i, sum(cnt[n] - 1 >= 3 for n in v) / max(len(v), 1)))
    s = pd.Series(dict(shared))
    return d.assign(shared_frac=s.reindex(d.index).values)


if __name__ == "__main__":
    sys.exit(main())
