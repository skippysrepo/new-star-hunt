"""Stage 7: finalist gate. For every star whose v2 period passed all >=3 consistency checks (and is not an alias):
  (a) per-ZTF-object test: every separate ZTF object (field/filter) with >=40 good epochs must show LS power at P
      in the top 1% of its own periodogram (P, 2P or P/2 accepted) -> n_obj_ok / n_obj
  (b) PS1 DR2 phase-free test at P and 2P (stage5_ps1.phase_free) -> fap_rank
  (c) novelty audit (stage6_novelty.audit): all-VizieR row-counted cone + SIMBAD
Writes out/stage7_finalists.json and prints a ranked table.
Usage: python stage7_finalists.py out/stage4_periods*.json [...]"""
import os, sys, json, glob, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import stage4_period as S4, stage5_ps1 as S5, stage6_novelty as N6
from astropy.timeseries import LombScargle
OUT = S4.OUT

def per_object(cid, P):
    z = np.load(f'{OUT}/lc/{cid}.npz'); meta = json.loads(str(z['meta'])); res = []
    for o, fid in meta.items():
        c = z[f'{o}_catflags'] == 0; t = z[f'{o}_hmjd'][c]; m = z[f'{o}_mag'][c]; e = z[f'{o}_magerr'][c]
        ok = np.isfinite(m) & (e < 0.2); t, m, e = t[ok], m[ok], e[ok]
        if len(t) < 40: continue
        T = t.max() - t.min(); ls = LombScargle(t, m, e)
        fg = np.linspace(1 / 60, min(25, 3 / P), 40000); pw = ls.power(fg)
        best = 1.0
        for k in (1, 2, 0.5):
            f0 = 1 / (P * k); w = np.abs(fg - f0) < 2 / T
            if not w.any(): continue
            pk = pw[w].max(); best = min(best, float((pw[~w] >= pk).mean()))
        res.append(dict(oid=o, filt=int(fid), n=int(len(t)), frac_above=best, ok=best < 0.01))
    return res

def seasons(cid, P, min_n=30):
    """Season test (the 807213400034863 lesson: 2018 high-cadence ZTF can fake a period). Split each filter's detrended
    light curve at gaps >60 d; in each season with >=min_n points, LS power at P (or 2P, P/2) must be in its own top 1%.
    Returns list of per-season dicts; a star passes with >=3 OK seasons, >=50% of all seasons OK, spanning >=2 calendar years."""
    D = S4.load(cid); res = []
    for f, (t, m, e) in D.items():
        y, _ = S4.period.detrend(t, m)
        cut = np.r_[0, np.nonzero(np.diff(t) > 60)[0] + 1, len(t)]
        for a, b in zip(cut[:-1], cut[1:]):
            if b - a < min_n: continue
            tt, yy, ee = t[a:b], y[a:b], e[a:b]; T = tt.max() - tt.min()
            if T < 3 * P: continue
            pw = LombScargle(tt, yy, ee).power(fg := np.linspace(1 / 60, min(25, 3 / P), 30000)); best = 1.0
            for k in (1, 2, 0.5):
                w = np.abs(fg - 1 / (P * k)) < 1.5 / T
                if w.any(): best = min(best, float((pw[~w] >= pw[w].max()).mean()))
            res.append(dict(filt=f, t0=float(tt.min()), n=int(b - a), frac_above=best, ok=best < 0.01))
    return res

def gaia_dr4(ra, dec, r=2.0):
    """Gaia DR4 variability within r arcsec (ESA archive sync TAP). Returns list of (source_id, sep, flag, best_class, in_vari_summary)."""
    from astroquery.gaia import Gaia
    import time
    q = f"""SELECT g.source_id, g.phot_variable_flag AS vf, g.phot_variable_best_class AS vc,
        DISTANCE(POINT({ra},{dec}), POINT(g.ra,g.dec))*3600 AS sep, vs.source_id AS vs_id
        FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.vari_summary AS vs ON vs.source_id=g.source_id
        WHERE 1=CONTAINS(POINT(g.ra,g.dec), CIRCLE({ra},{dec},{r/3600}))"""
    for k in range(5):
        try:
            t = Gaia.launch_job(q).get_results()
            return [(int(x['source_id']), float(x['sep']), str(x['vf']), str(x['vc']), not np.ma.is_masked(x['vs_id'])) for x in t]
        except Exception:
            if k == 4: raise
            time.sleep(5 * (k + 1))

def select(R):
    """Stars whose v2 period passed all >=3 checks (NSH_NEAR: also >=4 checks with exactly one failure), last record per cid."""
    seen = {}
    for r in R: seen[r['cid']] = r
    fin = []
    for cid, r in seen.items():
        V = r.get('v2') or {}
        if not V or V.get('n_checks', 0) < 3: continue
        near = os.environ.get('NSH_NEAR') and V['n_checks'] >= 4 and V['n_pass'] == V['n_checks'] - 1  # one failed check; downstream gates unchanged
        if V['n_pass'] != V['n_checks'] and not near: continue
        r['tier'] = 'near' if near else 'all'
        fin.append(r)
    return fin

def _reusable(d):
    return d is not None and 'n_season' in d and 'novelty_err' not in d and 'gaia_dr4' in d

def _leg_objects(d, cid, P):
    try: d['per_object'] = per_object(cid, P)
    except Exception as ex: d['per_object_err'] = str(ex)

def _leg_seasons(d, cid, P):
    try:
        se = seasons(cid, P); d['n_season'] = len(se); d['n_season_ok'] = sum(x['ok'] for x in se)
        d['season_years_ok'] = sorted({int((x['t0'] - 51544.5) / 365.25 + 2000) for x in se if x['ok']})
    except Exception as ex: d['season_err'] = str(ex)

def _leg_ps1(d, cid, ra, dec, P):
    try: d['ps1_P'] = S5.phase_free(cid, ra, dec, P); d['ps1_2P'] = S5.phase_free(cid, ra, dec, 2 * P)
    except Exception as ex: d['ps1_err'] = str(ex)

def _leg_novelty(d, cid, ra, dec):
    try:
        a = N6.audit(ra, dec, cache=f'{OUT}/novelty/{cid}.tsv')
        d['novel'] = a['novel']; d['hard'] = [(h['table'], h['min_sep']) for h in a['vizier']['hard']]
        d['simbad'] = a['simbad']; d['vizier_examined'] = a['vizier']['examined']
    except Exception as ex:
        d['novelty_err'] = str(ex)
        for c in (f'{OUT}/novelty/{cid}.tsv',):
            if os.path.exists(c): os.remove(c)  # never cache a truncated response

def _leg_dr4(d, ra, dec):
    try:
        g4 = gaia_dr4(ra, dec); d['gaia_dr4'] = g4
        d['dr4_variable'] = any(v == 'VARIABLE' or vs for _, _, v, _, vs in g4)
    except Exception as ex: d['dr4_err'] = str(ex)
    if d.get('dr4_variable'): d['novel'] = False; d.setdefault('hard', []); d['hard'] = list(d['hard'] or []) + [('gaiadr4.gaia_source VARIABLE', 0)]

def _seasons_ok(d):
    return d.get('n_season_ok', 0) >= 3 and d['n_season_ok'] >= 0.5 * d['n_season'] and len(d.get('season_years_ok', [])) >= 2

def _verdict(d):
    """NEW needs novelty, >=2 ZTF objects all showing P, PS1 phase-free rank < 0.01 and the season test; fills n_obj, n_obj_ok, ps1_best_rank."""
    po = d.get('per_object', []); d['n_obj'] = len(po); d['n_obj_ok'] = sum(x['ok'] for x in po)
    fr = [x.get('fap_rank', 1) for x in (d.get('ps1_P') or {}, d.get('ps1_2P') or {}) if x]
    d['ps1_best_rank'] = min(fr) if fr else None
    if not d.get('novel'): return 'UNAUDITED' if 'novelty_err' in d else 'KNOWN'
    full = d['n_obj'] >= 2 and d['n_obj_ok'] == d['n_obj'] and (d['ps1_best_rank'] or 1) < 0.01 and _seasons_ok(d)
    return 'NEW' if full else 'NEW-unconfirmed'

def audit_one(r):
    cid, ra, dec, P = r['cid'], r['ra'], r['dec'], r['v2']['P']
    d = dict(cid=cid, ra=ra, dec=dec, P=P, band=r['v2'].get('band'), tier=r.get('tier'))
    _leg_objects(d, cid, P); _leg_seasons(d, cid, P); _leg_ps1(d, cid, ra, dec, P); _leg_novelty(d, cid, ra, dec); _leg_dr4(d, ra, dec)
    d['verdict'] = _verdict(d)
    return d

def main(paths):
    R = []
    for p in paths: R += json.load(open(p))
    fin = select(R)
    print('all-pass finalists', len(fin))
    out = []
    old = {}
    if os.path.exists(f'{OUT}/stage7_finalists.json'):
        old = {d['cid']: d for d in json.load(open(f'{OUT}/stage7_finalists.json'))}
    for r in fin:
        if _reusable(old.get(r['cid'])): out.append(old[r['cid']]); continue
        d = audit_one(r); out.append(d)
        print(d['cid'], d['verdict'], 'P=%.6f' % d['P'], 'obj %d/%d' % (d['n_obj_ok'], d['n_obj']), 'ps1', d['ps1_best_rank'], 'seas %s/%s' % (d.get('n_season_ok'), d.get('n_season')), d.get('hard'), flush=True)
        json.dump(out, open(f'{OUT}/stage7_finalists.json', 'w'), default=str, indent=1)
    json.dump(out, open(f'{OUT}/stage7_finalists.json', 'w'), default=str, indent=1)
    return out

if __name__ == '__main__':
    main(sys.argv[1:] or sorted(glob.glob(f'{OUT}/stage4_periods*.json')))
