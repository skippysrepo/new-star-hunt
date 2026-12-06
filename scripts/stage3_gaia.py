"""Stage 3: Gaia DR3 context from IRSA TAP. Counterpart (nearest within 1.5"), neighbours within 10",
brightest neighbour contrast, and Gaia's own variability proxy A=sqrt(n_obs)/(flux/err), an independent-instrument check,
expressed as excess over the median of non-candidate Gaia stars at similar G in the same fields."""
import os, sys, numpy as np, pyvo
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord; import astropy.units as u_
HERE=os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
Q="""select u.oid, g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_over_error, g.ruwe, g.phot_variable_flag,
g.phot_g_n_obs, g.phot_g_mean_flux_over_error
from gaia_dr3_source g, TAP_UPLOAD.u u where CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ura,u.udec,0.0027778))=1"""
COLS=['gaia_id','gaia_sep','G','bp_rp','plx','plx_snr','ruwe','gaia_varflag','gaia_A','gaia_Aexcess','n_nb10','nb_brighter_within5','nb_brightest_dG','nb_brightest_sep']

def fetch(t):
    """Gaia DR3 sources within 10" of every candidate (TAP upload in chunks of 400, 3 tries each)."""
    s=pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP"); parts=[]
    for i in range(0,len(t),400):
        u=t[i:i+400]['oid','ra','dec']; u.rename_columns(['ra','dec'],['ura','udec'])
        for k in range(3):
            try: parts.append(s.run_sync(Q,uploads={'u':u}).to_table()); break
            except Exception as e: print('retry',i,str(e)[:100])
    return vstack(parts)

def baseline(g):
    """Adds the variability proxy A to g; returns the G bins and the median A per bin (dominated by non-variables)."""
    g['A']=np.sqrt(np.asarray(g['phot_g_n_obs'],float))/np.asarray(g['phot_g_mean_flux_over_error'],float)
    G=np.asarray(g['phot_g_mean_mag'],float); A=np.asarray(g['A'],float); ok=np.isfinite(G)&np.isfinite(A)
    bins=np.arange(8,22,0.5); base=np.array([np.nanmedian(A[ok&(G>=b)&(G<b+0.5)]) if (ok&(G>=b)&(G<b+0.5)).sum()>20 else np.nan for b in bins])
    return bins, base

def _f(v): return float(v) if v is not np.ma.masked else np.nan

def _neighbours(others, Gc):
    return dict(nb_brighter_within5=sum(1 for s_,Gn in others if s_<5 and Gn<Gc+1),
                nb_brightest_dG=min([Gn-Gc for s_,Gn in others],default=np.nan),nb_brightest_sep=min(others,key=lambda z:z[1])[0] if others else np.nan)

def counterpart(r, L, bins, base):
    """Gaia values for one candidate from its 10" neighbour list L; None when nothing lies within 1.5"."""
    c=SkyCoord(r['ra']*u_.deg,r['dec']*u_.deg)
    seps=[c.separation(SkyCoord(x['ra']*u_.deg,x['dec']*u_.deg)).arcsec for x in L]
    if not L or min(seps)>1.5: return None
    i=int(np.argmin(seps)); x=L[i]; Gc=_f(x['phot_g_mean_mag'])
    others=[(s_,float(y['phot_g_mean_mag'])) for j,(s_,y) in enumerate(zip(seps,L)) if j!=i and y['phot_g_mean_mag'] is not np.ma.masked]
    bi=int(np.clip(np.searchsorted(bins,Gc)-1,0,len(bins)-1)) if np.isfinite(Gc) else 0
    Ac=float(x['A']) if np.isfinite(x['A']) else np.nan
    return dict(gaia_id=int(x['source_id']),gaia_sep=seps[i],G=Gc,bp_rp=_f(x['bp_rp']),plx=_f(x['parallax']),plx_snr=_f(x['parallax_over_error']),
        ruwe=_f(x['ruwe']),gaia_varflag=str(x['phot_variable_flag']),gaia_A=Ac,gaia_Aexcess=Ac/base[bi] if np.isfinite(base[bi]) else np.nan,
        n_nb10=len(L)-1,**_neighbours(others,Gc))

def annotate(t, g):
    """Adds the COLS columns to candidate table t from the Gaia neighbour table g."""
    bins, base = baseline(g)
    by={}
    for r in g: by.setdefault(int(r['oid']),[]).append(r)
    cols={k:[] for k in COLS}
    for r in t:
        L=by.get(int(r['oid']),[]); vals=counterpart(r,L,bins,base)
        if vals is None:
            for k in cols: cols[k].append(np.nan if k not in('gaia_varflag',) else '')
            cols['n_nb10'][-1]=len(L); continue
        for k in cols: cols[k].append(vals[k])
    for k,v in cols.items(): t[k]=v
    return t

def main(inp):
    t=Table.read(inp); g=fetch(t); g.write(f'{HERE}/out/stage3_gaia_neighbours.ecsv',overwrite=True)
    annotate(t,g); t.write(f'{HERE}/out/stage3.ecsv',overwrite=True)
    print('with gaia counterpart',np.isfinite(np.asarray(t['G'],float)).sum(),'of',len(t),'| Aexcess>2:',(np.asarray(t['gaia_Aexcess'],float)>2).sum(),'| VARIABLE flag:',sum(1 for f in t['gaia_varflag'] if f=='VARIABLE'))

if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else f'{HERE}/out/stage2_unknown.ecsv')
