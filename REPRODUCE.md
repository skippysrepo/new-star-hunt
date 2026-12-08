# Reproduce candidate 9

ZTF J194657.63+270018.2 is the first target I would check. Its stored pixel test has
20 usable in-eclipse exposures on 13 distinct UTC dates, from 2018-05-19 through
2025-09-08. Multiple exposures on one night are not separate nights of evidence.
The median baseline-subtracted in-eclipse S/N is -6.88; the stacked dip is 0.5 arcsec
from the target position. TESS did not confirm this candidate.

| Quantity | Value |
|---|---|
| ZTF object ID | `640212300003236` |
| Gaia DR3 source ID | `2027877914138701056` |
| ZTF catalog position, ICRS degrees | RA 296.740112, Dec +27.005049 |
| Period | 16.785401116953913 days |
| T0 | 58223.87861829272 HMJD |
| ZTF r-band depth | 0.25 mag |
| First saved usable eclipse image | `ztf_20180519455312_000640_zr_c12_o_q3_scimrefdiffimg.fits.fz` |
| Last saved usable eclipse image | `ztf_20250908257245_000640_zr_c12_o_q3_scimrefdiffimg.fits.fz` |

The complete URLs, observation times, field/CCD/quadrant, errors and measurements
are in [exposures.csv](results/reproduction/exposures.csv). Filter `ztf_objectid`
to the value above. `in_eclipse_window=True` identifies the selected eclipse
frames; `usable_measurement=False` preserves failed downloads and masked apertures.
These exposures were selected using the original ephemeris and catalog dips.
They are not held-out discoveries.

All 35 usable candidate-9 cutouts (20 in eclipse, 15 out) are included in
[candidate9_cutouts](results/reproduction/candidate9_cutouts). The IRSA cutout
endpoint returned HTTP 503 during the 2026-12-08 check; these are the retained
original downloads, not a successful fresh download. The public light-curve
request did succeed, returning 1,010 good measurements for the exact object ID.

With `numpy`, `pandas` and `astropy` installed, run:

```sh
python scripts/reproduce_candidate9.py
```

This checks every archived cutout's hash, re-measures its aperture flux and noise,
recomputes the out-of-eclipse baseline and stacked dip map, and returns
`PIXEL_CONFIRMED`, median in-eclipse S/N -6.88 and offset 0.5 arcsec. The selection
and expected flux losses remain fixed at the original values.

## Fold the public photometry

Install `pandas` and `matplotlib`, then run this from the repository root. Select
the exact object ID: a positional cone can return neighboring objects and objects
from overlapping fields. Do not merge them into one light curve.

```python
import io
import urllib.parse
import urllib.request
import pandas as pd
import matplotlib.pyplot as plt

ra, dec = 296.740112, 27.005049
period, t0 = 16.785401116953913, 58223.87861829272
query = urllib.parse.urlencode({
    "POS": f"CIRCLE {ra} {dec} 0.0004", "BANDNAME": "r", "FORMAT": "csv"
})
url = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?" + query
data = pd.read_csv(io.BytesIO(urllib.request.urlopen(url).read()), dtype={"oid": str})
data = data[(data.oid == "640212300003236") & (data.catflags == 0)]
assert not data.empty, "The requested object was not returned; do not substitute a neighbor."
phase = ((data.hjd - 2400000.5 - t0) / period + 0.5) % 1 - 0.5
plt.scatter(phase, data.mag, s=4)
plt.gca().invert_yaxis()
plt.xlabel("Phase")
plt.ylabel("ZTF r magnitude")
plt.show()
```

The eclipse should be near phase zero. Re-finding the period, testing aliases and
checking for a contaminating neighbor are separate steps; this plot alone does
not establish the binary interpretation or novelty.

## What the tables establish

[nine_candidates.csv](nine_candidates.csv) has one row per candidate, retaining
the original columns and adding the first and last usable eclipse image, UTC
dates, exposure counts, Gaia nearest-source ID/separation/proper motion and
SIMBAD query results. It links to the full exposure table rather than squeezing
hundreds of observations into nine cells. Keep object IDs as strings when
importing into software: floating-point conversion can corrupt Gaia IDs.

The 2026-12-08 queries found the same nearest Gaia DR3 source ID for all nine.
There were no SIMBAD sources within the queried 10-arcsecond cones. An empty
SIMBAD cone means no source in that bounded search, not no object anywhere in
SIMBAD and not a measured separation of zero. The nearest-source separation is
left blank in that case. The query text, timestamp, raw CSV responses and response
hashes are retained in [results/reproduction](results/reproduction).

Gaia positions are propagated from each row's `ref_epoch` to each usable FITS
observation date using `pmra` and `pmdec`. `pmra` includes cos(dec). The largest
displacement among these targets over their saved exposures is about 0.105 arcsec.
This calculation is a first-order tangential-motion check, without annual parallax
or perspective acceleration. The per-exposure separation is to the fixed ZTF
catalog position, not a newly measured pixel centroid. The stored Gaia errors
are in mas, and proper motions/errors in mas/year. See the
[Gaia source-column definitions](https://irsa.ipac.caltech.edu/data/Gaia/dr3/gaia_dr3_source_colDescriptions.html).

## The uncertainty check is still open

The original novelty searches used fixed radii: Gaia variability 2 arcsec,
SIMBAD retrieval 10 arcsec with a 5-arcsecond variable-type veto, and VizieR
variability 5 arcsec. This packet's 10-arcsecond Gaia/SIMBAD cones retrieve context;
they are not uncertainty-derived matching thresholds. Sources that could move
into a cone from outside it have not been exhaustively searched.

The saved ZTF catalog positions lack a documented position reference epoch and
per-object positional covariance. The legacy `ra_deg_j2000` / `dec_deg_j2000`
column names must not be read as a measured epoch of 2000.0. FITS `ASTRRMS1/2`
describe the reference-star astrometric fit, not this faint target's centroid
uncertainty. They are retained as context and are not substituted for that
missing error budget.

Consequently `uncertainty_calibrated_match_radius_arcsec` is blank and
`association_status` is `PENDING_ZTF_EPOCH_AND_POSITIONAL_UNCERTAINTY`. Closing
that gap requires dated target centroids with uncertainties, propagated catalog
position covariances, and a declared association criterion that checks competing
neighbors. The small measured Gaia motions do not close it. This update does not
claim a new uncertainty-calibrated novelty audit or change the nine-candidate list.

## Exposure, pipeline and instrument independence

Separate ZTF exposures show recurrence. Difference-image photometry reprocesses
the same telescope exposures used for the catalog photometry, so shared image
defects and blending can affect both. It tests some catalog-photometry artifacts;
it is not independent telescope confirmation. In this nine-object set, only
candidate 1 meets the stored TESS confirmation criterion. Candidate 1's ZTF pixel
verdict remains `PIXEL_UNCLEAR`; four usable eclipse frames do not change that.

## Regenerate the tables offline

With `astropy` installed:

```sh
python scripts/reproduction_packet.py
python -m pytest -q tests/test_reproduction_packet.py
```

The generator uses frozen query responses, FITS-header extracts and the original
per-epoch pixel receipts. It does not re-query catalogs or download images.
`input_sha256.json` identifies its exact inputs. `fits_headers.json` records the
hash of each previously downloaded cutout. `candidate9_check.json` records the
failed fresh image request, successful light-curve request and successful offline
remeasurement of all 35 retained cutouts. That checks the reproduction route, not
a new blind validation of the discovery.
