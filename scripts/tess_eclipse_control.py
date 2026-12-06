"""Negative control for tess_eclipse_confirm: identical test on cached cutouts with T0 shifted by a wrong phase.
Usage: python tess_eclipse_control.py <real.jsonl> <out.jsonl> [shift ...]   (default shifts 0.23 0.37 0.71; 0.5 avoided = secondary)"""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(__file__)); import tess_eclipse_confirm as T
real = [json.loads(l) for l in open(sys.argv[1])]; outp = sys.argv[2]; shifts = [float(x) for x in sys.argv[3:]] or [0.23, 0.37, 0.71]
with open(outp, 'w') as f:
    for r in real:
        for sh in shifts:
            o = dict(objectid=r['objectid'], P=r['P'], T0=r['T0'] + sh * r['P'], w=r['w'], shift=sh, sectors=[])
            for s in r['sectors']:
                c = glob.glob(f"{T.RAW}/{r['objectid']}_s{s['sector']}/*.fits")
                if c:
                    try: o['sectors'].append(T.sector_test(c[0], r['ra'], r['dec'], r['P'], o['T0'], r['w']))
                    except Exception as e: o['sectors'].append(dict(sector=s['sector'], error=str(e)[:80]))
            f.write(json.dumps(o) + '\n'); f.flush()
