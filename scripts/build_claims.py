"""Join stage 11 (TESS), 10b (ZTF blend), 10c (Gaia host) and 12 (novelty) into the final claim table.
A star is CLAIMED as a new variable if: TESS_CONFIRMED and ON_TARGET and HOST_OK and novelty tier in (CLEAN, BROKER_ONLY).
Visually weak TESS folds (statistic passes, plot unconvincing) are flagged, not dropped; a human grade from the figure.
Usage: python build_claims.py  -> out/final_claims.json + out/final_claims.md"""
import json, os
from astropy.coordinates import SkyCoord; import astropy.units as u
H = os.environ.get('NSH_WORKDIR') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VISUAL_WEAK = {611210400009670: 'panel dominated by s43 outliers', 742212100023780: 'shallow', 742201100027814: 'partial eclipse sampled only',
               611211300014649: 'noisy'}

def J(p): return [json.loads(l) for l in open(f'{H}/{p}') if l.startswith('{')]

def label(n):
    out = []
    for oid, c in (n.get('alerce_class') or {}).items():
        lc = c.get('lc_classifier') or c.get('lc_classifier_periodic'); st = c.get('stamp_classifier')
        out.append(f"{oid} " + (f"lc {lc[0]} {lc[1]:.2f}" if lc else f"stamp {st[0]} {st[1]:.2f}" if st else 'no class'))
    return '; '.join(out)

def ztf_name(ra, dec):
    c = SkyCoord(ra * u.deg, dec * u.deg)
    return 'ZTF J' + c.ra.to_string(unit=u.hour, sep='', precision=2, pad=True) + c.dec.to_string(sep='', precision=1, alwayssign=True, pad=True)

def row(g, b, h, n):
    """One claim row: g Gaia/TESS record, b ZTF blend verdict, h Gaia host check, n novelty record (or None)."""
    o = g['objectid']; tier = n['tier'] if n else 'NOT_AUDITED'; n = n or {}
    claimed = b.get('verdict') == 'ON_TARGET' and h.get('host') == 'HOST_OK' and tier in ('CLEAN', 'BROKER_ONLY')
    return dict(name=ztf_name(g['ra'], g['dec']), objectid=o, codex_tier=g['tier'], ra=round(g['ra'], 5), dec=round(g['dec'], 5), gaia_dr3=g['gaia_dr3'], G=g['G'],
        bp_rp=g['bp_rp'], P=g['P'], T0_hmjd=round(g['T0'], 4), ztf_depth_mag=b.get('target_dmag'), tess_sectors=g['tess_sectors'], tess_fisher_p=g['tess_p'],
        blend=b.get('verdict'), host=h.get('host'), novelty=tier, vizier_coverage=n.get('vizier_coverage'), vizier_hard=n.get('vizier_hard'),
        dr4_variable=n.get('dr4_variable'), alerce=label(n), visual=VISUAL_WEAK.get(o, 'clear'), claimed=claimed)

def markdown(rows):
    L = ['| # | Name | ZTF objectid | Gaia DR3 | G | P (d) | T0 (HMJD) | ZTF depth (mag) | TESS sectors | TESS p | Novelty | ALeRCE (automated label) | TESS fold |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for i, r in enumerate([r for r in rows if r['claimed']], 1):
        L.append(f"| {i} | {r['name']} | {r['objectid']} | {r['gaia_dr3']} | {r['G']} | {r['P']} | {r['T0_hmjd']} | {r['ztf_depth_mag']} | "
                 f"{','.join(map(str, r['tess_sectors']))} | {r['tess_fisher_p']:.1e} | {r['novelty']} | {r['alerce']} | {r['visual']} |")
    L.append(''); L.append('Not claimed:')
    for r in rows:
        if not r['claimed']: L.append(f"- {r['name']} ({r['objectid']}): blend {r['blend']}, host {r['host']}, novelty {r['novelty']} {r['vizier_hard'] or ''} DR4var={r['dr4_variable']}")
    return L

def build(G, B, HO, N):
    """Claim rows for every TESS-confirmed star, claimed first, then top tier, then by TESS p."""
    rows = [row(g, B.get(g['objectid'], {}), HO.get(g['objectid'], {}), N.get(g['objectid'])) for g in G]
    rows.sort(key=lambda r: (not r['claimed'], r['codex_tier'] != 'top', r['tess_fisher_p']))
    return rows

def main():
    G = json.load(open(f'{H}/out/dossier/eb_confirmed_gaia.json'))
    B = {o['objectid']: o for o in J('out/ztf_blend_top.jsonl') + J('out/ztf_blend_second.jsonl')}
    HO = {o['objectid']: o for o in J('out/gaia_host.jsonl')}
    N = {o['objectid']: o for o in J('out/eb_novelty_top.jsonl') + J('out/eb_novelty_second.jsonl')}
    rows = build(G, B, HO, N)
    json.dump(rows, open(f'{H}/out/final_claims.json', 'w'), indent=1, default=str)
    L = markdown(rows)
    open(f'{H}/out/final_claims.md', 'w').write('\n'.join(L) + '\n')
    print(sum(r['claimed'] for r in rows), 'claimed of', len(rows)); print('\n'.join(L[-12:]))

if __name__ == '__main__':
    main()
