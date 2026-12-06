"""Stage 10b: run ztf_neighbour_eclipse on every TESS_CONFIRMED star and decide whether the eclipse belongs to the target.
Compare FLUX lost in eclipse, not magnitudes: a faint neighbour picking up a small PSF leak from a bright eclipser shows a big
dmag but a tiny flux loss. Per filter: dF = 10^(-0.4 med) * (1 - 10^(-0.4 dmag_in)).
Neighbour objects (sep >= 2", >= 3 in-eclipse epochs) are grouped into stars; each neighbour star is tested in the filter where it
has the most in-eclipse epochs (Stouffer z over its objects, sqrt(n_in) weights), so one 4-point object cannot decide.
ON_TARGET  = the target's own objects (sep<2") show the eclipse (dmag_in >= 0.05 at snr >= 5), and no neighbour star has
             z >= 3 with a flux loss >= 0.25 x the target's flux loss in that filter.
BLEND_RISK = otherwise (inspect by hand: the eclipser may be the neighbour, or the target may be unresolved from it).
Usage: python ztf_blend_all.py <codex csv> <summary jsonl> <out.jsonl>      (run)
       python ztf_blend_all.py --rescore <out.jsonl>                         (re-apply the verdict to saved per-object rows)"""
import os, sys, json, io, contextlib, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(__file__))

def _ok(x): return x.get('dmag_in') is not None and x['dmag_in'] == x['dmag_in']
def _dflux(x): return 10 ** (-0.4 * x['med']) * (1 - 10 ** (-0.4 * x['dmag_in']))

def _same_star(x, y):
    """Two ZTF objects are one star: within 1" when positions are stored, else separations within 0.5"."""
    if 'ra' in x and 'ra' in y:
        return abs(x['ra'] - y['ra']) * 3600 * abs(np.cos(np.radians(x['dec']))) < 1 and abs(x['dec'] - y['dec']) * 3600 < 1
    return 'ra' not in x and abs(x['sep'] - y['sep']) < 0.5

def _groups(nb):
    """Group a neighbour's ZTF objects (fields x filters) into stars: by position when stored, else by separation (0.5")."""
    G = []
    for x in sorted(nb, key=lambda x: x['sep']):
        for g in G:
            if _same_star(x, g[0]): g.append(x); break
        else: G.append([x])
    return G

def _target_dips(o):
    """The target's own objects (sep < 2") that show the eclipse."""
    return [x for x in o if x['sep'] < 2 and _ok(x) and (x.get('snr') or 0) >= 5 and x['dmag_in'] >= 0.05]

def _target_ref(o):
    """Target flux loss per filter, from target objects with a significant dip."""
    ref = {}
    for x in o:
        if x['sep'] < 2 and _ok(x) and (x.get('snr') or 0) >= 3 and x['dmag_in'] > 0: ref[x['filt']] = max(ref.get(x['filt'], 0), _dflux(x))
    return ref

def _usable_neighbour(x):
    return x['sep'] >= 2 and _ok(x) and x.get('snr') == x.get('snr') and x.get('snr') is not None and x.get('n_in', 0) >= 3

def _combine(X):
    """Stouffer z (sqrt(n_in) weights), n_in-weighted dmag and median magnitude over one star's objects in one filter."""
    n = [x['n_in'] for x in X]; w = np.sqrt(n)
    z = float(np.dot(w, [x['snr'] for x in X]) / np.sqrt((w ** 2).sum()))
    return z, float(np.average([x['dmag_in'] for x in X], weights=n)), float(np.median([x['med'] for x in X]))

def _ratio(dF, ref_f):
    return dF / ref_f if ref_f else (float('inf') if dF > 0 else 0.0)

def _star_test(g, ref):
    """Test one neighbour star in the filter where it has the most in-eclipse epochs."""
    by = {}
    for x in g: by.setdefault(x['filt'], []).append(x)
    f = max(by, key=lambda k: sum(x['n_in'] for x in by[k]))
    X = by[f]; z, dm, med = _combine(X)
    dF = 10 ** (-0.4 * med) * (1 - 10 ** (-0.4 * dm)) if dm > 0 else 0.0
    ratio = _ratio(dF, ref.get(f)); finite = ratio == ratio and ratio != float('inf')
    return dict(sep=g[0]['sep'], filt=f, n_obj=len(g), n_in=int(sum(x['n_in'] for x in X)), dmag_in=round(dm, 3), z=round(z, 1),
                flux_ratio=round(ratio, 3) if finite else None, contaminant=bool(z >= 3 and dm > 0 and ratio >= 0.25))

def verdict(objectid, o):
    tg = _target_dips(o); ref = _target_ref(o)
    stars = [_star_test(g, ref) for g in _groups([x for x in o if _usable_neighbour(x)])]
    bad = [s for s in stars if s['contaminant']]
    worst = max(stars, key=lambda s: (s['contaminant'], s['z']), default=None)
    return dict(objectid=int(objectid), verdict='ON_TARGET' if tg and not bad else 'BLEND_RISK',
                target_dmag=max([x['dmag_in'] for x in tg] or [0]), target_filters=sorted(ref), n_neighbour_stars=len(stars),
                contaminants=bad, worst_neighbour=worst, neighbour_stars=stars, objects=o)

def run(r):
    import ztf_neighbour_eclipse as Z
    try:
        with contextlib.redirect_stdout(io.StringIO()): o = Z.main(float(r.ra), float(r.dec), float(r.best_period_d), float(r.eph_t0_hmjd), 12.0)
    except Exception as e: return dict(objectid=int(r.objectid), error=str(e)[:120])
    return verdict(r.objectid, o)

def show(o): print(o['objectid'], o.get('verdict', 'ERR'), o.get('target_dmag'), o.get('worst_neighbour'), o.get('error', ''), flush=True)

if __name__ == '__main__':
    if sys.argv[1] == '--rescore':
        L = [json.loads(l) for l in open(sys.argv[2])]
        L = [verdict(o['objectid'], o['objects']) if 'objects' in o else o for o in L]
        open(sys.argv[2], 'w').write(''.join(json.dumps(o, default=str) + '\n' for o in L)); [show(o) for o in L]; sys.exit()
    df = pd.read_csv(sys.argv[1]); S = [json.loads(l) for l in open(sys.argv[2]) if l.startswith('{')]
    ids = {s['objectid'] for s in S if s['verdict'] == 'TESS_CONFIRMED'}
    out = sys.argv[3]; open(out, 'w').close()
    with ThreadPoolExecutor(int(os.environ.get('NTHREADS', 3))) as ex:
        for o in ex.map(run, [r for r in df.itertuples() if r.objectid in ids]):
            open(out, 'a').write(json.dumps(o, default=str) + '\n'); show(o)
