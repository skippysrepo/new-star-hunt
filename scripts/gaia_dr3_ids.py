"""Gaia DR3 counterpart (nearest within 5", IRSA TAP) and every other Gaia source within 5" for each TESS_CONFIRMED star.
Feeds stage 10c (gaia_host_check.py) and the claim table.
Usage: python gaia_dr3_ids.py <tier>:<codex csv>:<summary jsonl> [...] > out/dossier/eb_confirmed_gaia.json"""
import sys, json, numpy as np, pandas as pd, pyvo

def f(v, n=2):
    try: v = float(v); return round(v, n) if np.isfinite(v) else None
    except Exception: return None

def main(specs):
    s = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP'); out = []
    for spec in specs:
        tier, csv, summ = spec.split(':')
        df = pd.read_csv(csv).set_index('objectid')
        for x in (json.loads(l) for l in open(summ) if l.startswith('{')):
            if x['verdict'] != 'TESS_CONFIRMED': continue
            r = df.loc[x['objectid']]
            t = s.run_sync(f"""select source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe from gaia_dr3_source
               where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{5/3600}))=1""").to_table()
            sep = np.hypot((np.array(t['ra']) - r.ra) * np.cos(np.radians(r.dec)), np.array(t['dec']) - r.dec) * 3600
            o = np.argsort(sep); g = t[o[0]]
            out.append(dict(tier=tier, objectid=int(x['objectid']), ra=float(r.ra), dec=float(r.dec), P=float(r.best_period_d), T0=float(r.eph_t0_hmjd),
                            ztf_depth=str(r.primary_depth_mag), codex=r.verdict, gaia_dr3=int(g['source_id']), gaia_sep=f(sep[o[0]]), G=f(g['phot_g_mean_mag']),
                            bp_rp=f(g['bp_rp']), plx=f(g['parallax'], 3), ruwe=f(g['ruwe']), n_gaia_5as=len(t),
                            nb=[(f(sep[i], 1), f(t[i]['phot_g_mean_mag'])) for i in o[1:]],
                            tess_p=x['fisher_p'], tess_sectors=x['sectors_sup'], tess_depth=x['depth_ap3']))
    print(json.dumps(out, indent=1, default=str))

if __name__ == '__main__':
    main(sys.argv[1:])
