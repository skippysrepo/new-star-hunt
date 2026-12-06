"""Stage 4b: per candidate, combine each filter's light curves (median-aligned per objectid), period search, plot."""
import os, sys, json, glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor
from astropy.table import Table
sys.path.insert(0,os.path.dirname(__file__)); import period
HERE=os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=f'{HERE}/out'
FN={1:'g',2:'r',3:'i'}; COL={'g':'tab:green','r':'tab:red','i':'tab:purple'}
def load(cid):
    z=np.load(f'{OUT}/lc/{cid}.npz'); meta=json.loads(str(z['meta'])); per={}
    for o,f in meta.items():
        lc={k:z[f'{o}_{k}'] for k in ['hmjd','mag','magerr','catflags']}
        tt,mm,ee=period.clean(lc)
        if len(tt)<20: continue
        per.setdefault(FN[f],[]).append((tt,mm,ee,len(tt),o))
    out={}
    for f,L in per.items():
        L.sort(key=lambda x:-x[3]); ref=np.median(L[0][1])
        tt=np.concatenate([x[0] for x in L]); mm=np.concatenate([x[1]-np.median(x[1])+ref for x in L]); ee=np.concatenate([x[2] for x in L])
        o=np.argsort(tt); out[f]=(tt[o],mm[o],ee[o])
    return out
def one(row):
    cid,ra,dec=row
    try: D=load(cid)
    except Exception as e: return dict(cid=cid,error=str(e)[:80])
    V=period.analyse_v2(D); res={f:dict(P=v['P'],disp=v['disp'],ls_power=v['power'],amp=v['amp_detr'],n=v['n'],alias=v['alias'],peaks=[v['Pls']]) for f,v in V['filters'].items()}
    fig,ax=plt.subplots(2,2,figsize=(13,8))
    Pref=V.get('P')
    for f,(tt,mm,ee) in D.items():
        ax[0,0].plot(tt,mm,'.',ms=2,color=COL[f],label=f'{f} n={len(tt)}')
        if Pref:
            yy,_=period.detrend(tt,mm); yy=yy+np.median(mm)
            for a,P in [(ax[1,0],Pref),(ax[1,1],2*Pref)]:
                ph=((tt-58000.0)/P)%1; a.plot(np.r_[ph,ph+1],np.r_[yy,yy],'.',ms=2,color=COL[f])
    for a in [ax[0,0],ax[1,0],ax[1,1]]: a.invert_yaxis()
    ax[0,0].legend(); ax[0,0].set_xlabel('HMJD')
    txt=f'ZTF oid {cid}  RA {ra:.5f} Dec {dec:+.5f}\n'+'\n'.join(f"{f}: P={r['P']:.6f} d  disp={r['disp']:.2f}  LSpow={r['ls_power']:.2f}  amp95={r['amp']:.2f}  n={r['n']}  alias={r['alias']}  peaks={[round(p,4) for p in r['peaks'][:4]]}" for f,r in res.items() if r)+f"\nbest P={Pref} band={V.get('band')} checks={V.get('checks')}" 
    ax[0,1].axis('off'); ax[0,1].text(0,0.5,txt,fontsize=9,family='monospace',va='center',wrap=True)
    if Pref: ax[1,0].set_title(f'detrended, phased P={Pref:.6f} d (epoch 58000)'); ax[1,1].set_title(f'phased 2P={2*Pref:.6f} d')
    fig.tight_layout(); fig.savefig(f'{OUT}/plots/{cid}.png',dpi=80); plt.close(fig)
    return dict(cid=cid,ra=ra,dec=dec,v2=V)
if __name__=='__main__':
    t=Table.read(sys.argv[1]); rows=[(int(r['oid']),float(r['ra']),float(r['dec'])) for r in t if os.path.exists(f"{OUT}/lc/{int(r['oid'])}.npz")]
    with ProcessPoolExecutor(8) as ex: R=list(ex.map(one,rows))
    json.dump(R,open(sys.argv[2],'w'),default=float); print('done',len(R))
