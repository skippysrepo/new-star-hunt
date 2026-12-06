"""Stage 2: merge tiles, dedupe repeat ZTF objects (same star, different field/ccd) within 1.5", flag catalogued variables.
known  = any catalog source within 5" (VSX, Chen+2020 ZTF periodic + suspected, ASAS-SN, ATLAS) or 2" (Gaia DR3 vari classes, Mowlavi+2021 Gaia DR2 LAV)
blendrisk = a catalogued variable 5-30" away (possible contamination source; the V618 lesson)."""
import glob, os, sys, numpy as np
from astropy.table import Table, vstack
from scipy.spatial import cKDTree
sys.path.insert(0,os.path.dirname(__file__)); import catalogs as C
HERE=C.HERE
RAD={'gaiavar':2.0,'mowlavi':2.0}  # Gaia-astrometry catalogues: tight radius (21M-source Mowlavi table would otherwise eat ~10% of plane stars by chance)

def load_tiles():
    T=[Table.read(f) for f in sorted(glob.glob(f'{HERE}/raw/tiles/*.ecsv'))]
    for t,f in zip(T,sorted(glob.glob(f'{HERE}/raw/tiles/*.ecsv'))): t['tile']=os.path.basename(f)[:-5]; t.meta={}
    t=vstack([x for x in T if len(x)]); print('raw rows',len(t))
    t['amp']=np.abs(t['percentiles_95']-t['percentiles_05'])
    return t

def dedupe(t):
    """Keep the best-sampled ZTF object of every 1.5" group (repeat objects of one star in other fields/ccds)."""
    t.sort('ngoodobs',reverse=True)
    X=C._xyz(t['ra'],t['dec']); tree=cKDTree(X); keep=np.ones(len(t),bool); ch=2*np.sin(np.radians(1.5/3600)/2)
    for i in range(len(t)):
        if not keep[i]: continue
        for j in tree.query_ball_point(X[i],ch):
            if j>i: keep[j]=False
    return t[keep]

def blend_col(t, M):
    """Any catalogued variable within 30" of an uncatalogued star (excluding those within 5")."""
    br=[]
    for r in t:
        if r['known']: br.append(''); continue
        near=M.near(r['ra'],r['dec'],30); s=[f"{n}:{sep:.1f}" for n,l in near.items() for sep,_ in l[:2]]
        br.append(';'.join(s))
    return br

def main():
    t=dedupe(load_tiles()); print('unique stars',len(t))
    M=C.Matcher(); nn=M.nearest(np.asarray(t['ra']),np.asarray(t['dec']))
    known=np.zeros(len(t),bool)
    for n in C.CATS:
        rad=RAD.get(n,5.0); t['sep_'+n]=nn[n]; known|=nn[n]<rad; print(n,f'within {rad}"',(nn[n]<rad).sum())
    t['known']=known
    t['blend']=blend_col(t,M)
    t.write(f'{HERE}/out/stage2_all.ecsv',overwrite=True)
    u=t[~t['known']]; u.write(f'{HERE}/out/stage2_unknown.ecsv',overwrite=True)
    print('unknown',len(u),'of',len(t),'| unknown w/o catalogued variable in 30"',sum(1 for b in u['blend'] if not b))

if __name__=='__main__':
    main()
