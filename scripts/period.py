"""Stage 4 period engine: clean a ZTF light curve, Lomb-Scargle (1 & 3 harmonics), PDM-style P vs 2P choice, alias flags."""
import numpy as np
from astropy.timeseries import LombScargle
ALIASES=[1.0,0.5,1/3,2.0,29.53,14.77,365.25,182.6]
def clean(lc):
    t=np.asarray(lc['hmjd'],float); m=np.asarray(lc['mag'],float); e=np.asarray(lc['magerr'],float); f=np.asarray(lc['catflags'],int)
    ok=(f==0)&np.isfinite(m)&(e>0)&(e<0.2)
    t,m,e=t[ok],m[ok],e[ok]
    if len(m)<30: return t,m,e
    med=np.median(m); mad=1.4826*np.median(np.abs(m-med))+1e-3
    ok=np.abs(m-med)<8*mad if mad>0 else np.ones_like(m,bool)
    return t[ok],m[ok],e[ok]
def binned_dispersion(t,m,P,nb=40):
    ph=(t/P)%1; idx=(ph*nb).astype(int); tot=0; n=0
    for k in range(nb):
        s=m[idx==k]
        if len(s)>1: tot+=np.var(s)*len(s); n+=len(s)
    return tot/max(n,1)/np.var(m)
def distinct_peaks(f,pw,base,k=5):
    """Indices of the k highest LS peaks separated by more than 2/base in frequency."""
    peaks=[]
    for i in np.argsort(pw)[::-1]:
        if all(abs(f[i]-f[j])>2/base for j in peaks): peaks.append(i)
        if len(peaks)==k: break
    return peaks
def analyse(t,m,e,pmin=0.04,pmax=1500):
    if len(t)<40: return None
    base=t.max()-t.min(); fmin=1/min(pmax,base); fmax=1/pmin
    f=np.arange(fmin,fmax,1/(base*8))
    ls=LombScargle(t,m,e); pw=ls.power(f,method='fast')
    peaks=distinct_peaks(f,pw,base)
    # refine top peaks with 3-harmonic model on a fine local grid; choose min binned dispersion among P, 2P
    best=None
    for i in peaks:
        for mult in (1,2):
            P=mult/f[i]
            if P>base/2: continue
            d=binned_dispersion(t,m,P)
            if best is None or d<best[1]: best=(P,d,float(pw[i]),mult)
    if best is None: return None
    P=best[0]; ff=np.linspace(1/P*(1-2e-4),1/P*(1+2e-4),2001)
    p3=LombScargle(t,m,e,nterms=3).power(ff); P=1/ff[np.argmax(p3)]
    disp=binned_dispersion(t,m,P)
    fap=float(ls.false_alarm_probability(best[2],minimum_frequency=fmin,maximum_frequency=fmax,method='baluev'))
    alias=[a for a in ALIASES if abs(P/a-1)<0.01 or abs(P/(2*a)-1)<0.01]
    amp=float(np.percentile(m,97.5)-np.percentile(m,2.5))
    return dict(P=float(P),disp=float(disp),ls_power=best[2],doubled=best[3]==2,fap=fap,alias=alias,amp=amp,n=int(len(t)),base=float(base),
                peaks=[float(1/f[i]) for i in peaks],medmag=float(np.median(m)),mederr=float(np.median(e)))

# ---- v2: detrended short-period search with independent-subset consistency ----
def detrend(t,m,win=40.0):
    """subtract a running median trend (bins of win/2 days, linear interpolation)."""
    b=np.floor((t-t.min())/(win/2)).astype(int); cen=[];med=[]
    for k in np.unique(b):
        s=b==k
        if s.sum()>=5: cen.append(np.median(t[s])); med.append(np.median(m[s]))
    if len(cen)<2: return m-np.median(m), np.zeros_like(m)+np.median(m)
    tr=np.interp(t,cen,med); return m-tr, tr
def top_freq(t,y,e,fmin,fmax,base):
    f=np.arange(fmin,fmax,1/(base*8)); pw=LombScargle(t,y,e).power(f,method='fast')
    i=int(np.argmax(pw)); return f[i],float(pw[i]),f,pw
def same_period(P1,P2,tol=0.002):
    return any(abs(P1*k/P2-1)<tol for k in (1,2,0.5))
def consistency(D,f,P,pmin,pmax):
    """Other filters and the two time halves of band f must independently peak at the same period."""
    checks={}
    for g,(t,m,e) in D.items():
        if len(t)<60: continue
        y,_=detrend(t,m); base=t.max()-t.min()
        checks[g]=same_period(1/top_freq(t,y,e,1/pmax,1/pmin,base)[0],P)
    if f in D:
        t,m,e=D[f]; y,_=detrend(t,m); mid=np.median(t)
        for name,s in [('half1',t<mid),('half2',t>=mid)]:
            if s.sum()>=40:
                base=t[s].max()-t[s].min(); checks[name]=same_period(1/top_freq(t[s],y[s],e[s],1/pmax,1/pmin,base)[0],P,tol=0.005)
    return checks
def analyse_v2(D,pmin=0.04,pmax=30.0):
    """D: dict filter->(t,m,e). Returns best detrended short period with consistency flags, plus long-term stats."""
    out={'filters':{}}
    best=None
    for f,(t,m,e) in D.items():
        if len(t)<60: continue
        y,tr=detrend(t,m); base=t.max()-t.min()
        f0,p0,ff,pw=top_freq(t,y,e,1/pmax,1/pmin,base)
        P=1/f0
        d1=binned_dispersion(t,y,P); d2=binned_dispersion(t,y,2*P)
        Pb=2*P if d2<0.85*d1 else P
        fap=float(LombScargle(t,y,e).false_alarm_probability(p0,minimum_frequency=1/pmax,maximum_frequency=1/pmin,method='baluev'))
        al=[a for a in ALIASES[:3]+[29.53] if abs(P/a-1)<0.005]
        out['filters'][f]=dict(P=float(Pb),Pls=float(P),power=p0,fap=fap,disp=float(min(d1,d2)),alias=al,n=int(len(t)),
                               amp_detr=float(np.percentile(y,97.5)-np.percentile(y,2.5)),trend_range=float(np.percentile(tr,95)-np.percentile(tr,5)),
                               rms_detr=float(np.std(y)),mederr=float(np.median(e)))
        if not al and (best is None or p0>best[1]): best=(f,p0,Pb,P)
    if best is None: out['P']=None; return out
    f,_,Pb,P=best; out['P']=Pb; out['band']=f
    checks=consistency(D,f,P,pmin,pmax)
    out['checks']=checks
    out['n_pass']=sum(checks.values()); out['n_checks']=len(checks)
    return out
