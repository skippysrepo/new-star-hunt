"""Summarise tess_eclipse_confirm output into a per-star verdict (mechanical rules, no judgement):
informative sector = >=1 predicted eclipse sampled and a finite 3x3-aperture depth.
support  = informative sector with rank <= 0.05 and depth < 0;   contradict = informative, >=2 events, rank > 0.5.
localised = in at least one supporting sector the deepest pixel of the dip map is within 1 px of the target.
TESS_CONFIRMED: >=2 supporting sectors, localised, Fisher-combined p (over informative sectors) < 1e-3, and supports > contradicts.
TESS_SUPPORT: >=1 supporting sector and Fisher p < 0.01.   TESS_UNINFORMATIVE: no informative sector.   else TESS_NOT_SEEN.
Sectors numbered >= 1000 (2026 one-week SPOC products, e.g. s1751) are excluded: over a 7-day baseline the 2-day running-median
detrend leaves ~20% offsets (seen in out/dossier/tess_eb_confirmed.png v1), so their ranks are not trustworthy."""
import sys, json, numpy as np
from scipy.stats import combine_pvalues

def _informative(s):
    ap = s.get('ap3') or {}
    return (s.get('sector') or 0) < 1000 and s.get('n_events', 0) >= 1 and bool(np.isfinite(ap.get('depth', np.nan) or np.nan)) and (ap.get('n_null') or 0) > 5

def _supports(s): return s['ap3']['rank'] <= 0.05 and s['ap3']['depth'] < 0

def _contradicts(s): return s['n_events'] >= 2 and s['ap3']['rank'] > 0.5

def _label(inf, sup, con, loc, p):
    if not inf: return 'TESS_UNINFORMATIVE'
    if len(sup) >= 2 and loc and p < 1e-3 and len(sup) > len(con): return 'TESS_CONFIRMED'
    return 'TESS_SUPPORT' if sup and p < 0.01 else 'TESS_NOT_SEEN'

def verdict(r):
    inf = [s for s in r['sectors'] if _informative(s)]
    sup = [s for s in inf if _supports(s)]
    con = [s for s in inf if _contradicts(s)]
    loc = any((s.get('dip_offset_pix') is not None and s['dip_offset_pix'] <= 1.5) for s in sup)
    ps = [max(s['ap3']['rank'], 1.0 / (s['ap3']['n_null'] + 1)) for s in inf]
    p = float(combine_pvalues(ps, method='fisher')[1]) if ps else None
    return dict(objectid=r['objectid'], P=r['P'], n_inf=len(inf), n_sup=len(sup), n_con=len(con), localised=loc, fisher_p=p,
                verdict=_label(inf, sup, con, loc, p), sectors_sup=[s['sector'] for s in sup], sectors_con=[s['sector'] for s in con],
                depth_ap3=[round(s['ap3']['depth'], 4) for s in sup])

if __name__ == '__main__':
    R = [verdict(json.loads(l)) for l in open(sys.argv[1])]
    for x in R: print(json.dumps(x))
    from collections import Counter; print(Counter(x['verdict'] for x in R))
