# Field-640 helper scripts (run from the workspace; kept here as text so the receipts are reproducible)

## gaia17.py

```python
import sys, json, pandas as pd, pyvo
O = sys.argv[1]
conf = [json.loads(l) for l in open(f'{O}/tess33_summary.jsonl')]
ids = {int(r['objectid']) for r in conf if r.get('verdict') == 'TESS_CONFIRMED'}
s = pd.read_csv(f'{O}/tess_in33.csv'); s = s[s.objectid.isin(ids)]
tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap'); out = []
for _, r in s.iterrows():
    q = f"""SELECT CAST(source_id AS VARCHAR(24)) AS sid, phot_g_mean_mag AS g,
      DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS sep
      FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{6/3600})) ORDER BY sep"""
    t = tap.search(q).to_table(); rows = [(str(x['sid']), None if x['g'] is None or str(x['g'])=='--' else float(x['g']), round(float(x['sep']),2)) for x in t]
    if not rows: out.append(dict(objectid=int(r.objectid), G=None, target_sep=None, source_id=None, nb=[])); continue
    tg = rows[0]
    out.append(dict(objectid=int(r.objectid), G=tg[1], target_sep=tg[2], source_id=tg[0], nb=[[sp, g] for _, g, sp in rows[1:]]))
    print(r.objectid, tg, len(rows)-1, file=sys.stderr)
json.dump(out, open(f'{O}/host17_gaia.json', 'w'))
print(len(out), 'of', len(ids))
```

## gaia_dr4_cone.py

```python
import sys, json, pandas as pd, pyvo
csv, out = sys.argv[1], sys.argv[2]
s = pd.read_csv(csv); tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap'); res = []
for _, r in s.iterrows():
    q = f"""SELECT CAST(source_id AS VARCHAR(24)) AS sid, phot_g_mean_mag AS g,
      DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS sep
      FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{6/3600})) ORDER BY sep"""
    for k in range(4):
        try: t = tap.search(q).to_table(); break
        except Exception as e: err = e
    else: res.append(dict(objectid=int(r.objectid), error=str(err)[:200])); continue
    rows = [(str(x['sid']), None if str(x['g']) == '--' else float(x['g']), round(float(x['sep']), 2)) for x in t]
    tg = rows[0] if rows else (None, None, None)
    res.append(dict(objectid=int(r.objectid), G=tg[1], target_sep=tg[2], source_id=tg[0], nb=[[sp, g] for _, g, sp in rows[1:]], catalogue='gaiadr4'))
    print(r.objectid, tg, [(sp, None if g is None else round(g, 2)) for _, g, sp in rows[1:]], file=sys.stderr)
json.dump(res, open(out, 'w'))
```

## broker640.py

```python
"""Field-640 BROKER_ONLY claims: join tess33 summary (second machine), blend17, host17 (string-cast Gaia ids), nov17 via build_claims."""
import sys, json, pandas as pd
sys.path.insert(0, './scripts'); import build_claims as BC
O = sys.argv[1]; R = sys.argv[2]
J = lambda p: [json.loads(l) for l in open(p) if l.startswith('{')]
S = {r['objectid']: r for r in J(f'{O}/tess33_summary.jsonl') if r['verdict'] == 'TESS_CONFIRMED'}
s = pd.read_csv(f'{O}/survivors_640.csv').set_index('objectid')
HG = {g['objectid']: g for g in json.load(open(f'{O}/host17_gaia.json'))}
G = []
for o, t in S.items():
    x = s.loc[o]; h = HG[o]
    G.append(dict(objectid=o, tier='zscan-640', ra=float(x.ra), dec=float(x.dec), gaia_dr3=h['source_id'], G=round(h['G'], 2),
                  bp_rp=None if pd.isna(x.bp_rp) else round(float(x.bp_rp), 2), P=round(float(t['P']), 6), T0=float(x.eph_t0_hmjd),
                  tess_sectors=t['sectors_sup'], tess_p=t['fisher_p']))
B = {o['objectid']: o for o in J(f'{O}/blend17.jsonl')}
HO = {o['objectid']: o for o in J(f'{O}/host17_combined.jsonl')}  # HOST_AMBIGUOUS if the DR3 or the DR4 cone says so
BC.VISUAL_WEAK.update({640205300008750: 'noisy', 640210200027193: 'shallow, noisy', 640201200087929: 'weak', 640207100104197: 'weak', 640201300022219: 'noisy'})
N = {o['objectid']: o for o in J(f'{O}/nov17.jsonl')}
rows = BC.build(G, B, HO, N)
json.dump(rows, open(f'{R}/broker_x640_claims.json', 'w'), indent=1, default=str)
print(sum(r['claimed'] for r in rows), 'claimed of', len(rows)); print('\n'.join(BC.markdown(rows)))
```
