"""Build the nine-candidate audit tables offline from frozen service/FITS receipts.

Run: python scripts/reproduction_packet.py [repository-root]
Catalog retrieval cones are NOT uncertainty-calibrated association thresholds.
No observation, uncertainty, or non-detection is invented when a field is missing.
"""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u


def load_json(path):
    return json.loads(path.read_text())


def read_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line]


def separation(ra, dec, other_ra, other_dec):
    return float(SkyCoord(float(ra) * u.deg, float(dec) * u.deg).separation(
        SkyCoord(float(other_ra) * u.deg, float(other_dec) * u.deg)).arcsec)


def propagate(row, epoch):
    """First-order tangential proper motion; pmra already includes cos(dec).

    Not an apparent-place solution: no parallax or perspective acceleration.
    Missing proper motion stays missing, not a measured zero.
    """
    if row.get('pmra') in ('', None) or row.get('pmdec') in ('', None):
        return None
    dt = float(epoch) - float(row['ref_epoch'])
    east, north = float(row['pmra']) * dt, float(row['pmdec']) * dt
    coord = SkyCoord(float(row['ra']) * u.deg, float(row['dec']) * u.deg)
    moved = coord.directional_offset_by(math.atan2(east, north) * u.rad,
                                        math.hypot(east, north) * u.mas)
    return float(moved.ra.deg), float(moved.dec.deg)


def nearest(rows, ra, dec):
    if not rows:
        return None, None
    scored = [(separation(ra, dec, r['ra'], r['dec']), r) for r in rows]
    sep, row = min(scored, key=lambda pair: pair[0])
    return row, sep


def catalog_rows(receipt, target):
    return [r for r in receipt['rows'] if separation(
        target['ra_deg_j2000'], target['dec_deg_j2000'], r['ra'], r['dec'])
        <= receipt['retrieval_radius_arcsec']]


def write_csv(path, rows):
    if not rows:
        raise ValueError(f'No rows for {path}')
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def frame_row(target, epoch, headers, source):
    oid = target['ztf_objectid']
    row = dict(ztf_objectid=oid, filefracday=str(epoch['ffd']),
               band=epoch.get('band', ''), receipt=source,
               in_eclipse_window=epoch.get('inwin', ''),
               usable_measurement=epoch.get('snr') is not None,
               snr=epoch.get('snr'), flux_loss_ratio=epoch.get('ratio'),
               error=epoch.get('error', ''))
    key = f"{oid}_{epoch['ffd']}_{epoch.get('band', '')}"
    row.update(headers.get(key, {}))
    return row


def add_gaia(row, candidates, catalog, frames):
    target, sep = nearest(candidates, row['ra_deg_j2000'], row['dec_deg_j2000'])
    row['gaia_retrieval_radius_arcsec'] = catalog['retrieval_radius_arcsec']
    row['gaia_query_utc'] = catalog['queried_at_utc']
    row['gaia_nearest_source_id'] = target['source_id'] if target else ''
    row['gaia_static_separation_arcsec'] = sep
    row['gaia_id_agrees_with_original'] = bool(target and target['source_id'] == row['gaia_dr3'])
    if target is None:
        row['gaia_status'] = 'NO_SOURCE_IN_RETRIEVAL_CONE'
        return
    row['gaia_status'] = 'NEAREST_SOURCE_NOT_STATISTICAL_ASSOCIATION'
    for key in ('ref_epoch', 'ra', 'dec', 'pmra', 'pmdec', 'ra_error', 'dec_error',
                'pmra_error', 'pmdec_error'):
        row[f'gaia_{key}'] = target[key]
    offsets = []
    for frame in frames:
        if 'observation_mjd_utc' not in frame:
            continue
        year = Time(float(frame['observation_mjd_utc']), format='mjd', scale='utc').jyear
        pos = propagate(target, year)
        frame['gaia_pm_applied'] = pos is not None
        if pos is None:
            continue
        frame['gaia_ra_at_observation_deg'], frame['gaia_dec_at_observation_deg'] = pos
        frame['gaia_to_fixed_ztf_position_arcsec'] = separation(
            row['ra_deg_j2000'], row['dec_deg_j2000'], *pos)
        offsets.append(separation(target['ra'], target['dec'], *pos))
    row['gaia_max_pm_shift_over_saved_exposures_arcsec'] = max(offsets) if offsets else None
    row['gaia_pm_status'] = 'PROPAGATED' if offsets else 'UNAVAILABLE'


def add_simbad(row, candidates, catalog):
    target, sep = nearest(candidates, row['ra_deg_j2000'], row['dec_deg_j2000'])
    row['simbad_retrieval_radius_arcsec'] = catalog['retrieval_radius_arcsec']
    row['simbad_query_utc'] = catalog['queried_at_utc']
    row['simbad_nearest_main_id'] = target['main_id'] if target else ''
    row['simbad_static_separation_arcsec'] = sep
    row['simbad_status'] = 'SOURCE_IN_CONE_REVIEW_REQUIRED' if target else 'NO_SOURCE_WITHIN_10_ARCSEC'
    row['simbad_pm_status'] = 'NOT_APPLICABLE_NO_SOURCE' if target is None else 'NOT_PROPAGATED'


def add_exposures(row, frames, pixel):
    usable = [f for f in frames if f['usable_measurement'] and f.get('observation_utc')]
    eclipse = sorted([f for f in usable if f['in_eclipse_window']], key=lambda f: f['observation_utc'])
    row['usable_in_eclipse_exposures'] = len(eclipse)
    row['usable_out_of_eclipse_exposures'] = len(usable) - len(eclipse)
    row['in_eclipse_distinct_utc_dates'] = len({f['observation_utc'][:10] for f in eclipse})
    row['pixel_verdict'] = pixel['verdict']
    row['pixel_median_snr_in'] = pixel.get('median_snr_in')
    row['pixel_dip_offset_arcsec'] = pixel.get('dip_offset_arcsec')
    endpoints = zip(('first', 'last'), (eclipse[0], eclipse[-1])) if eclipse else ()
    for label, frame in endpoints:
        for key in ('observation_utc', 'observation_mjd_utc', 'image_id', 'difference_cutout_url'):
            row[f'{label}_in_eclipse_{key}'] = frame[key]
    row['exposure_table'] = 'results/reproduction/exposures.csv'


def build(root):
    folder = root / 'results/reproduction'
    catalogs = load_json(folder / 'catalog_queries.json')
    headers = load_json(folder / 'fits_headers.json')
    targets = list(csv.DictReader((root / 'inputs/nine_candidates_original.csv').open()))
    pixels = {}
    for name in ('clean_diffimg.jsonl', 'clean_x640_diffimg.jsonl'):
        for pixel in read_jsonl(root / 'results' / name):
            pixels[str(pixel['objectid'])] = (pixel, f'results/{name}')
    exposures = []
    for target in targets:
        pixel, source = pixels[target['ztf_objectid']]
        frames = [frame_row(target, e, headers, source) for e in pixel['epochs']]
        add_exposures(target, frames, pixel)
        add_gaia(target, catalog_rows(catalogs['gaia'], target), catalogs['gaia'], frames)
        add_simbad(target, catalog_rows(catalogs['simbad'], target), catalogs['simbad'])
        target.update(coordinate_frame='ICRS; legacy column suffix j2000 is not an epoch',
                      ztf_position_reference_epoch='UNKNOWN', ztf_position_sigma_arcsec=None,
                      uncertainty_calibrated_match_radius_arcsec=None,
                      association_status='PENDING_ZTF_EPOCH_AND_POSITIONAL_UNCERTAINTY')
        exposures.extend(frames)
    write_csv(root / 'nine_candidates.csv', targets)
    write_csv(folder / 'exposures.csv', exposures)
    inputs = ['inputs/nine_candidates_original.csv', 'results/clean_diffimg.jsonl',
              'results/clean_x640_diffimg.jsonl', 'results/reproduction/catalog_queries.json',
              'results/reproduction/fits_headers.json', 'scripts/reproduction_packet.py']
    manifest = {p: hashlib.sha256((root / p).read_bytes()).hexdigest() for p in inputs}
    (folder / 'input_sha256.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return targets, exposures


if __name__ == '__main__':
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
    stars, epochs = build(base)
    print(f'{len(stars)} candidates, {len(epochs)} attempted exposure rows')
