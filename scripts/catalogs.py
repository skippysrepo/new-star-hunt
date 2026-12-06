"""Local variable-star catalogs (VizieR CfA mirror snapshots) with cached numpy positions + KD-tree matching."""
import os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
HERE=os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CATS=['vsx','gaiavar','chen2020','asassn','atlas','chen2020s','mowlavi']
def _xyz(ra,dec):
    ra=np.radians(ra);dec=np.radians(dec); return np.c_[np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]
def load(name):
    cache=f'{HERE}/raw/cat_{name}.parquet'
    if os.path.exists(cache): return pd.read_parquet(cache)
    df=pd.read_csv(f'{HERE}/raw/cat_{name}.tsv',sep='\t',comment='#',dtype=str,skip_blank_lines=True,on_bad_lines='skip',engine='c')
    df=df.iloc[2:]  # units + dashes rows
    df.columns=['ra','dec']+list(df.columns[2:])
    df['ra']=pd.to_numeric(df['ra'],errors='coerce'); df['dec']=pd.to_numeric(df['dec'],errors='coerce')
    df=df.dropna(subset=['ra','dec']).reset_index(drop=True)
    for c in df.columns[2:]: df[c]=df[c].str.strip()
    df.to_parquet(cache); return df
class Matcher:
    def __init__(s,names=CATS):
        s.cats={n:load(n) for n in names}; s.trees={n:cKDTree(_xyz(d.ra.values,d.dec.values)) for n,d in s.cats.items()}
    def near(s,ra,dec,radius_arcsec):
        """dict cat -> list of (sep_arcsec, row dict) within radius for one position"""
        x=_xyz(np.atleast_1d(ra),np.atleast_1d(dec))[0]; ch=2*np.sin(np.radians(radius_arcsec/3600)/2); out={}
        for n,t in s.trees.items():
            idx=t.query_ball_point(x,ch)
            if idx:
                d=s.cats[n].iloc[idx]; sep=np.degrees(2*np.arcsin(np.linalg.norm(_xyz(d.ra.values,d.dec.values)-x,axis=1)/2))*3600
                out[n]=sorted([(float(a),r) for a,r in zip(sep,d.to_dict('records'))],key=lambda z:z[0])
        return out
    def nearest(s,ra,dec):
        """per catalog nearest separation in arcsec (vectorised)"""
        X=_xyz(ra,dec); res={}
        for n,t in s.trees.items():
            d,i=t.query(X); res[n]=np.degrees(2*np.arcsin(d/2))*3600; res[n+'_idx']=i
        return res
