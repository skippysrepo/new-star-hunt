"""Fetch ZTF DR23 light curves from IRSA's public HATS parquet on AWS S3 by objectid + position."""
import csv, functools, pyarrow.fs as pafs, pyarrow.parquet as pq
import astropy.units as u
from astropy_healpix import HEALPix
ROOT="ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats/dataset"
import os; HERE=os.environ.get('NSH_WORKDIR') or __file__.rsplit('/',2)[0]
@functools.lru_cache(1)
def _parts():
    return {(int(r[0]),int(r[2])) for r in list(csv.reader(open(f'{HERE}/raw/partition_info.csv')))[1:]}
@functools.lru_cache(1)
def _fs(): return pafs.S3FileSystem(anonymous=True, region='us-east-1', connect_timeout=30, request_timeout=120)
def partition_path(ra,dec):
    P=_parts()
    for o in range(7,-1,-1):
        p=int(HEALPix(nside=2**o,order='nested').lonlat_to_healpix(ra*u.deg,dec*u.deg))
        if (o,p) in P: return f"{ROOT}/Norder={o}/Dir={(p//10000)*10000}/Npix={p}/part0.snappy.parquet"
    raise KeyError((ra,dec))
def fetch(path, oids, columns=None):
    """Return list of dict rows for the given objectids from one partition file."""
    t=pq.read_table(path,filesystem=_fs(),filters=[('objectid','in',list(map(int,oids)))],columns=columns)
    return t.to_pylist()

def fetch_lean(path, oids, columns=('objectid','filterid','lightcurve')):
    """Memory-lean: read objectid column to locate target rows, then decode only the needed row groups one at a time
    and keep only the target rows. Returns list of dict rows."""
    import numpy as np, pyarrow as pa
    pf=pq.ParquetFile(path,filesystem=_fs()); want=set(map(int,oids)); out=[]
    md=pf.metadata; ci=pf.schema_arrow.get_field_index('objectid')
    for g in range(md.num_row_groups):
        st=md.row_group(g).column(ci).statistics
        if st is not None and st.has_min_max and not any(st.min<=o<=st.max for o in want): continue
        ids=pf.read_row_group(g,columns=['objectid']).column(0).to_numpy()
        idx=np.nonzero(np.isin(ids,list(want)))[0]
        if len(idx)==0: continue
        tb=pf.read_row_group(g,columns=list(columns)).take(pa.array(idx))
        out.extend(tb.to_pylist()); del tb
    return out
