"""Stage 5: independent-instrument check. Pan-STARRS1 DR2 single-epoch detections (2009-2014, MAST) phased with the ZTF period.
Template = binned median ZTF curve (same filter g/r) ; statistic = Pearson r between PS1 mags and template prediction,
plus permutation p-value (shuffle PS1 epochs over random trial periods). Reports phase-drift uncertainty over the gap."""
import os, sys, json, io, urllib.request, numpy as np
sys.path.insert(0,os.path.dirname(__file__)); import stage4_period as S4
OUT=S4.OUT
PSF={1:'g',2:'r',3:'i',4:'z',5:'y'}
def ps1(ra,dec,cid):
    f=f'{OUT}/ps1/{cid}.csv'
    if not os.path.exists(f):
        u=f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra={ra}&dec={dec}&radius=0.00042&pagesize=5000&columns=%5BobjID,obsTime,filterID,psfFlux,psfFluxErr,psfQfPerfect,infoFlag,infoFlag2,infoFlag3,ra,dec%5D"
        open(f,'wb').write(urllib.request.urlopen(u,timeout=120).read())
    import pandas as pd
    try: d=pd.read_csv(f)
    except Exception: return None
    if len(d)==0: return None
    d=d[(d.psfFlux>0)&(d.psfQfPerfect>0.9)]
    d['mag']=-2.5*np.log10(d.psfFlux/3631.0); d['err']=1.0857*d.psfFluxErr/d.psfFlux
    return d[d.err<0.1]
def template(t,m,P,nb=25):
    ph=(t/P)%1; edges=np.linspace(0,1,nb+1); idx=np.minimum((ph*nb).astype(int),nb-1)
    med=np.array([np.median(m[idx==k]) if (idx==k).sum()>2 else np.nan for k in range(nb)])
    ok=np.isfinite(med); xc=(edges[:-1]+edges[1:])/2
    return lambda p: np.interp(p,np.r_[xc[ok]-1,xc[ok],xc[ok]+1],np.r_[med[ok],med[ok],med[ok]])
def check(cid,ra,dec,P,perr):
    D=S4.load(cid); d=ps1(ra,dec,cid)
    if d is None or len(d)<5: return dict(cid=cid,ps1_n=0)
    res=dict(cid=cid,ps1_n=int(len(d)),bands={})
    rng=np.random.default_rng(0)
    for f in ['g','r']:
        if f not in D: continue
        s=d[d.filterID.map(PSF)==f]
        if len(s)<5: continue
        t,m,e=D[f]; tmpl=template(t,m,P); tp=s.obsTime.values; mp=s.mag.values
        pred=tmpl((tp/P)%1); r=np.corrcoef(pred,mp)[0,1]
        null=[]
        for _ in range(400):
            Pn=P*rng.uniform(0.9,1.1); tn=template(t,m,P)  # same template shape, wrong phases
            null.append(np.corrcoef(tn((tp/Pn+rng.uniform())%1),mp)[0,1])
        null=np.array(null); pval=float((np.sum(null>=r)+1)/(len(null)+1))
        drift=float(perr*(t.min()-tp.mean())/P**2) if perr else np.nan  # cycles of phase uncertainty at PS1 epoch
        res['bands'][f]=dict(n=int(len(s)),r=float(r),p=pval,ps1_rms=float(np.std(mp)),ztf_amp_pred_rms=float(np.std(pred)),phase_drift_cycles=abs(drift),slope=float(np.polyfit(pred,mp,1)[0]))
    return res
def phase_free(cid,ra,dec,P,fspan=(0.5,2.0),n=20000):
    """PS1-only test that needs no phase coherence across the PS1->ZTF gap: LS power of PS1 epochs (all bands, per-band mean removed)
    at f=1/P (max within +-1/T_ps1 window), ranked against powers on a dense grid f in [fspan]*f0 excluding a +-3% neighbourhood."""
    from astropy.timeseries import LombScargle
    d=ps1(ra,dec,cid)
    if d is None or len(d)<8: return dict(cid=cid,ps1_n=0 if d is None else int(len(d)))
    d=d.copy(); d['res']=d.mag-d.groupby('filterID').mag.transform('median'); t=d.obsTime.values; y=d.res.values; e=d.err.values
    T=t.max()-t.min(); f0=1/P; ls=LombScargle(t,y,e)
    win=np.linspace(f0-1/T,f0+1/T,200); pk=float(ls.power(win).max())
    grid=np.linspace(fspan[0]*f0,fspan[1]*f0,n); grid=grid[np.abs(grid/f0-1)>0.03]
    pw=ls.power(grid)
    # null must use the same window width: max-power over blocks of width 2/T
    w=max(1,int(round((2/T)/(grid[1]-grid[0])))); blocks=[pw[i:i+w].max() for i in range(0,len(pw)-w,w)]
    rank=float((np.sum(np.array(blocks)>=pk)+1)/(len(blocks)+1))
    return dict(cid=cid,ps1_n=int(len(d)),bands={int(k):int(v) for k,v in d.filterID.value_counts().items()},T_ps1=float(T),power_at_P=pk,fap_rank=rank,n_blocks=len(blocks),ps1_rms=float(np.std(y)))
