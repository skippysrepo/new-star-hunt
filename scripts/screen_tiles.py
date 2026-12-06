"""Stage 1: server-side variability screen of ZTF DR24 objects tables at IRSA TAP.
Selects r-band objects with many epochs, low von Neumann ratio (correlated epoch-to-epoch change)
and robust 5-95 percentile amplitude. One cone per tile, resumable."""
import sys, os, json, time, numpy as np, pyvo
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord; import astropy.units as u
HERE=os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R=0.5
Q="""select oid,ra,dec,filtercode,field,ccdid,qid,ngoodobs,medianmag,magrms,vonneumannratio,
percentiles_05,percentiles_95,refchi,refsharp,medmagerr,chisq,astrometricrms
from ztf_objects_dr24 where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r}))=1
and filtercode='zr' and ngoodobs>200 and medianmag between 13 and 19.5
and vonneumannratio<0.8 and ABS(percentiles_95-percentiles_05)>0.15"""
GRIDS={'A':([-12,-6,-2,2,6,12],range(20,225,10)),'B':([-12,-6,-2,2,6,12],range(25,225,10)),'C':([-30,-20,20,30],range(20,225,15))}
def tiles(grids='A'):
    out=[]
    for g in grids:
      bs,ls=GRIDS[g]
      for b in bs:
        for l in ls:
            c=SkyCoord(l=l*u.deg,b=b*u.deg,frame='galactic').icrs
            if c.dec.deg>-25: out.append((f"l{l:03d}b{b:+03d}",c.ra.deg,c.dec.deg))
    return out
def run(t):
    name,ra,dec=t; f=f"{HERE}/raw/tiles/{name}.ecsv"
    if os.path.exists(f): return name,'cached'
    s=pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
    for k in range(3):
        try:
            t0=time.time(); r=s.search(Q.format(ra=ra,dec=dec,r=R),maxrec=1000000).to_table()
            r.meta={'tile':name,'ra':ra,'dec':dec,'r':R}; r.write(f,overwrite=True)
            return name,len(r),round(time.time()-t0)
        except Exception as e: err=str(e)[:150]; time.sleep(10)
    return name,'ERR',err
if __name__=='__main__':
    T=tiles(sys.argv[2] if len(sys.argv)>2 else 'A'); print(len(T),'tiles',flush=True)
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex:
        for res in ex.map(run,T): print(*res,flush=True)
