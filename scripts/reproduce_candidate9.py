"""Re-measure the archived candidate-9 cutouts; no network or external workdir.

Selection/ephemeris and expected flux losses stay fixed at the original values.
This is a reproduction of pixel photometry, not an independent discovery search.
"""
import hashlib
import json
from pathlib import Path

from astropy.io import fits

import ztf_diffimg_check as D

ROOT = Path(__file__).resolve().parents[1]
OID = 640212300003236


def reproduce(root=ROOT):
    folder = root / 'results/reproduction'
    headers = json.loads((folder / 'fits_headers.json').read_text())
    source = next(json.loads(line) for line in (root / 'results/clean_x640_diffimg.jsonl').read_text().splitlines()
                  if json.loads(line)['objectid'] == OID)
    epochs = []
    for original in source['epochs']:
        if original.get('snr') is None:
            continue  # original failures remain in exposures.csv, not zero-flux measurements
        key = f"{OID}_{original['ffd']}_{original['band']}"
        path = folder / 'candidate9_cutouts' / (key + '.fits')
        if hashlib.sha256(path.read_bytes()).hexdigest() != headers[key]['fits_sha256']:
            raise ValueError(f'Cutout hash mismatch: {path.name}')
        with fits.open(path) as hdus:
            flux, noise, _, grid, seeing = D.measure(hdus, 296.740112, 27.005049)
        epochs.append(dict(ffd=original['ffd'], band=original['band'], inwin=original['inwin'],
                           dmag=original['dmag'], exp=original['exp'], flux=round(flux, 1),
                           noise=round(noise, 1), seeing=round(seeing, 2), grid=[round(g, 1) for g in grid]))
    D.apply_baseline(epochs)
    summary = D.summarise(epochs)
    verdict = D.verdict(summary)
    return dict(objectid=str(OID), checked_cutouts=len(epochs), verdict=verdict, **summary,
                method='Archived pixels remeasured; original selection and expected flux losses retained')


if __name__ == '__main__':
    print(json.dumps(reproduce(), indent=2))
