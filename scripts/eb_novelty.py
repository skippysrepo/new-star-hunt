"""Second, independent novelty pass for candidates found by another route (cross-route check).
Per star: row-counted all-VizieR cone 5" (stage6_novelty.vizier; hard = variability/suspected tables), SIMBAD 10" (variable otype within 5"),
Gaia DR4 within 2" (phot_variable_flag VARIABLE or vari_summary membership), ALeRCE ZTF objects within 3" (alert stream, with the
ALeRCE ML labels recorded), Gaia Science Alerts within 60".
Tiers: CLEAN = no record anywhere; BROKER_ONLY = uncatalogued, but an ALeRCE alert object (ML label) exists;
KNOWN = catalogue / DR4 / SIMBAD variable / Gaia alert (final even if another leg errored); ERR = undecided because a leg failed.
Each leg is cached per star in out/eb_nov_cache/ (the CfA VizieR cone is ~0.5 MB, takes ~70 s and truncates under load),
so a rerun only re-queries the legs that failed.
Usage: [LEGS=dr4,simbad,alerce,vizier] [NTHREADS=3] python eb_novelty.py <in.csv with objectid,ra,dec> <out.jsonl>
Without the vizier leg the output is a pre-screen: KNOWN is final, CLEAN/BROKER_ONLY still need the cone."""
import os, sys, json, time, urllib.request, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(__file__)); import stage6_novelty as N6, stage7_finalists as S7
HERE = os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = f'{HERE}/out/eb_nov_cache'
from astropy.coordinates import SkyCoord; import astropy.units as u
GA = pd.read_csv(f'{HERE}/raw/alerts/gaia_alerts.csv', skipinitialspace=True)
GA.columns = [c.strip().lstrip('#').strip() for c in GA.columns]
GAc = SkyCoord(ra=pd.to_numeric(GA['RaDeg']).values * u.deg, dec=pd.to_numeric(GA['DecDeg']).values * u.deg)

def alerce(ra, dec, r=3):
    url = f'https://api.alerce.online/ztf/v1/objects/?ra={ra}&dec={dec}&radius={r}&page_size=20'
    d = json.load(urllib.request.urlopen(url, timeout=60)); return [x['oid'] for x in d.get('items', [])]

def alerce_class(oid):
    """ALeRCE top-ranked labels for an alert object (ML classifier output, not a published catalogue)."""
    d = json.load(urllib.request.urlopen(f'https://api.alerce.online/ztf/v1/objects/{oid}/probabilities', timeout=60))
    return {x['classifier_name']: (x['class_name'], round(x['probability'], 3)) for x in d if x.get('ranking') == 1
            and x['classifier_name'] in ('lc_classifier_top', 'lc_classifier_periodic', 'lc_classifier', 'stamp_classifier')}

def retry(f, n=3):
    for k in range(n):
        try: return f()
        except Exception:
            if k == n - 1: raise
            time.sleep(10 * (k + 1))

def leg(oid, name, fn):
    """Per-star, per-leg cache: a leg that succeeded is never re-queried."""
    os.makedirs(CACHE, exist_ok=True); f = f'{CACHE}/{oid}_{name}.json'
    if os.path.exists(f): return json.load(open(f))
    v = fn(); json.dump(v, open(f, 'w'), default=str); return json.load(open(f))

KEY_TABLES = ['B/vsx/vsx', 'B/gcvs/gcvs_cat', 'II/366/catalog', 'J/ApJS/249/18/table2', 'J/ApJS/249/18/table3', 'J/AJ/156/241/table4',
              'I/358/vclassre', 'I/358/veb', 'I/358/vst', 'J/A+A/648/A44/tabled1', 'J/ApJS/258/16/tess-ebs', 'J/A+A/652/A120/table1']
KW_PANELS = ['Stars:variable', 'Binaries:eclipsing']

def _get(q, timeout=180):
    """CfA asu-tsv via curl; returns text only if complete (HTTP 200 and a final newline), else raises."""
    import subprocess, urllib.parse
    u = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + q
    r = subprocess.run(['curl', '-s', '--max-time', str(timeout), '-w', '\n%{http_code}', u], capture_output=True, timeout=timeout + 20)
    body, _, code = r.stdout.decode('utf8', 'replace').rpartition('\n')
    if code != '200' or not body.endswith('\n'): raise IOError(f'incomplete asu-tsv ({code}, {len(body)} bytes)')
    return body

def _vz(ra, dec, r=5):
    """Robust VizieR novelty leg. (1) the indexed all-catalogue cone (ALLCONE_TRIES, default 1; CfA truncates it with HTTP 200 for some
    positions); (2) always: keyword panels Stars:variable + Binaries:eclipsing; (3) always: the key variability tables
    queried by name. hard = union of variability-table hits; coverage says which parts completed."""
    import urllib.parse
    pos = f'-c={ra}%20{dec:+}&-c.rs={r}&-out.max=5&-out.add=_r'; parts = {}; hits = []
    for k in range(int(os.environ.get('ALLCONE_TRIES', 1))):  # CfA cuts this cone at 60 s server-side; one try is enough to know
        try: parts['all_cone'] = N6.parse(_get(pos, 240)); break
        except Exception as e: parts['all_cone_err'] = str(e)[:80]
    for kw in KW_PANELS:
        parts['kw:' + kw] = retry(lambda: N6.parse(_get(f'-kw.Astronomy={urllib.parse.quote(kw)}&' + pos)))
    parts['key_tables'] = retry(lambda: N6.parse(_get('-source=' + urllib.parse.quote(' '.join(KEY_TABLES)) + '&' + pos)))
    hard, soft = {}, {}
    for name, v in parts.items():
        if not isinstance(v, dict): continue
        for h in v['hard']: hard[h['table']] = h['min_sep']
        for h in v['soft']: soft[h['table']] = h['min_sep']
    return dict(examined={k: v['examined'] for k, v in parts.items() if isinstance(v, dict)},
                coverage='all-cone complete' if 'all_cone' in parts else 'all-cone truncated; keyword panels + key tables complete',
                hard=sorted(hard.items()), soft=sorted(soft.items()))

def _vizier_leg(o, legs):
    if 'vizier' not in legs: o['vizier_err'] = 'not run'; return
    try:
        v = leg(o['objectid'], 'vizier', lambda: _vz(o['ra'], o['dec']))
        o['vizier_examined'] = v['examined']; o['vizier_coverage'] = v['coverage']; o['vizier_hard'] = v['hard']; o['vizier_soft'] = v['soft']
    except Exception as e: o['vizier_err'] = str(e)[:100]

def _simbad_leg(o):
    try:
        s = leg(o['objectid'], 'simbad', lambda: retry(lambda: N6.simbad(o['ra'], o['dec'])))
        o['simbad'] = s; o['simbad_var'] = [x for x in s if x['sep'] < 5 and N6.VARIABLE_OTYPES.search(x['otype'])]
    except Exception as e: o['simbad_err'] = str(e)[:100]

def _dr4_leg(o):
    try: g = leg(o['objectid'], 'dr4', lambda: S7.gaia_dr4(o['ra'], o['dec'])); o['dr4'] = g; o['dr4_variable'] = any(f == 'VARIABLE' or vs for _, _, f, _, vs in g)
    except Exception as e: o['dr4_err'] = str(e)[:100]

def _alerce_leg(o):
    oid = o['objectid']
    try:
        o['alerce'] = leg(oid, 'alerce', lambda: retry(lambda: alerce(o['ra'], o['dec'])))
        o['alerce_class'] = {a: leg(oid, f'alerce_{a}', lambda: retry(lambda: alerce_class(a))) for a in o['alerce']}
    except Exception as e: o['alerce_err'] = str(e)[:100]

def _tier(o):
    errs = [k for k in o if k.endswith('_err')]
    known = bool(o.get('vizier_hard') or o.get('simbad_var') or o.get('dr4_variable') or o['gaia_alerts_60as'])
    o['novel'] = None if errs else not (known or o.get('alerce'))
    o['tier'] = 'KNOWN' if known else 'ERR' if errs else 'CLEAN' if not o.get('alerce') else 'BROKER_ONLY'

def one(row, legs=('dr4', 'simbad', 'alerce', 'vizier')):
    oid, ra, dec = int(row.objectid), float(row.ra), float(row.dec); o = dict(objectid=oid, ra=ra, dec=dec)
    _vizier_leg(o, legs); _simbad_leg(o); _dr4_leg(o); _alerce_leg(o)
    sep = SkyCoord(ra * u.deg, dec * u.deg).separation(GAc).arcsec; o['gaia_alerts_60as'] = list(GA['Name'][sep < 60]) if (sep < 60).any() else []
    _tier(o)
    return o

if __name__ == '__main__':
    df = pd.read_csv(sys.argv[1]); outp = sys.argv[2]
    legs = tuple(os.environ.get('LEGS', 'dr4,simbad,alerce,vizier').split(','))
    if 'vizier' not in legs: outp += '.fast'
    open(outp, 'w').close()  # cache makes reruns cheap; always write a complete file
    with ThreadPoolExecutor(int(os.environ.get('NTHREADS', 3))) as ex:
        for o in ex.map(lambda r: one(r, legs), list(df.itertuples())):
            open(outp, 'a').write(json.dumps(o, default=str) + '\n')
            print(o['objectid'], o['tier'], o.get('vizier_hard'), o.get('dr4_variable'), o.get('alerce'), o.get('gaia_alerts_60as'),
                  [x for x in (o.get('vizier_err'), o.get('dr4_err'), o.get('simbad_err'), o.get('alerce_err')) if x and x != 'not run'], flush=True)
