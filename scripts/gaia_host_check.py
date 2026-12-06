"""Stage 10c: host ambiguity from Gaia's higher resolution. ZTF (~2" FWHM) can merge two Gaia sources into one object; then the
blend test (10b) has no separate neighbour to fold and cannot tell which star eclipses. For each Gaia DR3 source within 6" of
the target: it could host the eclipse if the depth it would need, d_obs x (f_target + f_nb) / f_nb (G-band fluxes), is <= 1,
where d_obs is the target's ZTF flux-depth. If such a source has no ZTF object of its own (no ZTF object within 0.7" of its
separation in the 10b output), the verdict is HOST_AMBIGUOUS (the variable is real and new at this position, but which Gaia
source it belongs to needs higher-resolution photometry). Otherwise HOST_OK.
Usage: python gaia_host_check.py <eb_confirmed_gaia.json> <blend.jsonl> [<blend.jsonl> ...] > out.jsonl"""
import sys, json
G = json.load(open(sys.argv[1])); B = {}
for p in sys.argv[2:]:
    for l in open(p):
        o = json.loads(l); B[o['objectid']] = o
for g in G:
    b = B.get(g['objectid'])
    if b is None or 'objects' not in b: print(json.dumps(dict(objectid=g['objectid'], host='NO_BLEND_RUN'))); continue
    d_obs = 1 - 10 ** (-0.4 * b['target_dmag']); ft = 10 ** (-0.4 * g['G']); amb = []; res = []
    for sep, Gn in g['nb']:
        if Gn is None or sep is None: continue
        fn = 10 ** (-0.4 * Gn); need = d_obs * (ft + fn) / fn
        resolved = any(abs(x['sep'] - sep) < 0.7 for x in b['objects'] if x['sep'] >= 1.5)
        row = dict(sep=sep, G=Gn, depth_needed=round(need, 2), ztf_resolved=resolved)
        (amb if need <= 1 and not resolved else res).append(row)
    print(json.dumps(dict(objectid=g['objectid'], host='HOST_AMBIGUOUS' if amb else 'HOST_OK', d_obs=round(d_obs, 3), could_host_unresolved=amb, other=res)))
