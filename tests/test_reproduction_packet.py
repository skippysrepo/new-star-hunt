"""Offline checks of public evidence lineage and astrometric edge cases."""
import csv
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location('reproduction_packet', ROOT / 'scripts/reproduction_packet.py')
RP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RP)


def test_proper_motion_cosine_wrap_and_missing():
    moved = RP.propagate(dict(ra=359.9999, dec=60, pmra=1000, pmdec=0, ref_epoch=2016), 2017)
    assert RP.separation(359.9999, 60, *moved) == pytest.approx(1, abs=1e-7)
    assert moved[0] < 0.001  # crosses RA=0; RA angle shifts by about 2 arcsec
    assert moved[0] == pytest.approx(0.00045555556, abs=1e-8)
    assert RP.propagate(dict(ra=1, dec=2, pmra='', pmdec=3, ref_epoch=2016), 2020) is None
    backwards = RP.propagate(dict(ra=1, dec=0, pmra=1000, pmdec=0, ref_epoch=2016), 2015)
    assert backwards[0] < 1


def test_empty_cone_is_not_zero_separation_or_missing_star():
    row = dict(ra_deg_j2000=1, dec_deg_j2000=2)
    RP.add_simbad(row, [], dict(retrieval_radius_arcsec=10, queried_at_utc='fixture'))
    assert row['simbad_static_separation_arcsec'] is None
    assert row['simbad_status'] == 'NO_SOURCE_WITHIN_10_ARCSEC'
    assert row['simbad_nearest_main_id'] == ''


def test_all_nine_and_all_attempts_reproduce_offline(tmp_path):
    for sub in ('inputs', 'results', 'scripts'):
        (tmp_path / sub).mkdir()
    manifest = json.loads((ROOT / 'results/reproduction/input_sha256.json').read_text())
    for name in manifest:
        dst = tmp_path / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, dst)
    stars, frames = RP.build(tmp_path)
    assert len(stars) == 9
    assert len({s['ztf_objectid'] for s in stars}) == 9
    assert len(frames) == 372
    assert sum(f['usable_measurement'] for f in frames) == 250
    assert all(s['gaia_id_agrees_with_original'] for s in stars)
    assert all(s['uncertainty_calibrated_match_radius_arcsec'] is None for s in stars)
    assert all(s['simbad_static_separation_arcsec'] is None for s in stars)
    assert stars[8]['usable_in_eclipse_exposures'] == 20
    assert stars[8]['in_eclipse_distinct_utc_dates'] == 13
    for relative in ('nine_candidates.csv', 'results/reproduction/exposures.csv',
                     'results/reproduction/input_sha256.json'):
        assert (tmp_path / relative).read_bytes() == (ROOT / relative).read_bytes()
    written = list(csv.DictReader((tmp_path / 'nine_candidates.csv').open()))
    assert written[0]['gaia_dr3'] == '2162471812554524416'


def test_exposure_metadata_matches_original_receipts():
    frames = list(csv.DictReader((ROOT / 'results/reproduction/exposures.csv').open()))
    for name in ('clean_diffimg.jsonl', 'clean_x640_diffimg.jsonl'):
        for source in RP.read_jsonl(ROOT / 'results' / name):
            selected = [f for f in frames if f['ztf_objectid'] == str(source['objectid'])]
            if not selected:
                continue
            assert len(selected) == len(source['epochs'])
            assert [f['filefracday'] for f in selected] == [str(e['ffd']) for e in source['epochs']]
            for frame, epoch in zip(selected, source['epochs']):
                assert frame['error'] == epoch.get('error', '')
                if epoch.get('snr') is not None:
                    assert float(frame['snr']) == epoch['snr']
                    assert frame['image_id'].startswith('ztf_' + str(epoch['ffd']) + '_')
                    assert frame['observation_utc']


def test_archived_pixels_reproduce_and_corrupt_input_is_rejected(tmp_path):
    sys.path.insert(0, str(ROOT / 'scripts'))
    import reproduce_candidate9 as C9
    measured = C9.reproduce()
    assert measured['checked_cutouts'] == 35
    assert measured['verdict'] == 'PIXEL_CONFIRMED'
    assert measured['median_snr_in'] == -6.88
    assert measured['dip_offset_arcsec'] == 0.5
    assert measured['n_in'] == 20 and measured['n_out'] == 15
    folder = tmp_path / 'results/reproduction'
    folder.mkdir(parents=True)
    shutil.copyfile(ROOT / 'results/reproduction/fits_headers.json', folder / 'fits_headers.json')
    shutil.copyfile(ROOT / 'results/clean_x640_diffimg.jsonl', tmp_path / 'results/clean_x640_diffimg.jsonl')
    cutouts = folder / 'candidate9_cutouts'
    cutouts.mkdir()
    (cutouts / '640212300003236_20180519455312_zr.fits').write_bytes(b'corrupted fixture')
    with pytest.raises(ValueError, match='Cutout hash mismatch'):
        C9.reproduce(tmp_path)
