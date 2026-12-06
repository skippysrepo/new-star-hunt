"""Stage 4: fetch all ZTF DR23 light curves (every field/filter) for candidates from S3 HATS parquet, run period search per filter,
write per-candidate JSON + NPZ + vetting PNG (raw LC, periodogram peaks, phase-folded at P and 2P)."""
import os, sys, json, numpy as np, pyvo, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from astropy.table import Table
sys.path.insert(0,os.path.dirname(__file__)); import ztflc, period
HERE=ztflc.HERE; OUT=f'{HERE}/out'
inp=sys.argv[1]; t=Table.read(inp)
s=pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
Q="""select u.cid, o.oid, o.filtercode, o.ngoodobs from ztf_objects_dr24 o, TAP_UPLOAD.u u
where CONTAINS(POINT('ICRS',o.ra,o.dec),CIRCLE('ICRS',u.ura,u.udec,0.000417))=1"""
u=Table(); u['cid']=t['oid']; u['ura']=t['ra']; u['udec']=t['dec']
m=s.run_sync(Q,uploads={'u':u}).to_table(); print('ztf objects',len(m),flush=True)
oids=defaultdict(list)
for r in m: oids[int(r['cid'])].append((int(r['oid']),str(r['filtercode'])))
bypart=defaultdict(list)
done={int(f.split('/')[-1][:-4]) for f in __import__('glob').glob(f'{OUT}/lc/*.npz')}
for r in t:
    if int(r['oid']) in done: continue
    bypart[ztflc.partition_path(float(r['ra']),float(r['dec']))].append(int(r['oid']))
print('partitions',len(bypart),flush=True)
def work(item):
    path,cids=item; want=[o for c in cids for o,_ in oids[c]]
    try: rows=ztflc.fetch_lean(path,want)
    except Exception as e: return path,0,str(e)[:100]
    by={int(r['objectid']):r for r in rows}
    for c in cids:
        L={o:by[o] for o,_ in oids[c] if o in by}
        np.savez_compressed(f'{OUT}/lc/{c}.npz',**{f'{o}_{k}':np.asarray(v) for o,r in L.items() for k,v in r['lightcurve'].items()},
                            meta=json.dumps({str(o):int(r['filterid']) for o,r in L.items()}))
    return path,len(rows),''
with ThreadPoolExecutor(int(os.environ.get('NTHREADS',4))) as ex:
    for res in ex.map(work,list(bypart.items())): print('part',*res,flush=True)
