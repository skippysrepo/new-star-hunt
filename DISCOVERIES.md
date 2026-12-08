# The nine

Nine candidate eclipsing binaries with no matching variability record found in the checked catalogues and alert streams. Six are in ZTF field 769 (Cygnus), three in
field 640 (Vulpecula). Each is localised to its own Gaia DR3 source. Search and tests ran 2026-12-04 to 2026-12-05;
the live AAVSO VSX check ran 2026-12-06.

Ephemeris: Min I = T0 + P x E (T0 in HMJD, from the ZTF scan). Gaia DR3 photometry is G / BP-RP. "Pixel" is the
difference-image test (stage 10d): median in-eclipse signal-to-noise, ratio of measured to expected flux loss, and the
offset of the dip from the target. "TESS" is the second-telescope test (stage 11).

| # | Name | ZTF objectid | Gaia DR3 | G / BP-RP | P (d) | T0 | r depth | Pixel (10d) | TESS (11) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | ZTF J211024.66+444731.3 | 769204300067117 | 2162471812554524416 | 19.01 / 1.62 | 3.450870744 | 58220.674695 | 0.62 | **UNCLEAR**: S/N -4.4, ratio 0.76 (g band), offset 2.06" beyond the 2.0" threshold | **CONFIRMED**: sectors 16, 55, 56, 75, 76; p = 7.9e-5; on the target pixel |
| 2 | ZTF J211214.45+464733.2 | 769208100081280 | 2164407262261297792 | 18.47 / 1.39 | 14.523318595 | 58230.411561 | 0.59 | **CONFIRMED**: S/N -8.5, ratio 0.78, 0.5" | support, p = 1.3e-3 |
| 3 | ZTF J212423.74+460038.0 | 769207400063390 | 1972124634433334656 | 18.26 / 1.82 | 30.936640453 | 58237.530567 | 0.26 | **CONFIRMED**: S/N -5.8, ratio 0.79, 0.71" | support, p = 6.6e-3 |
| 4 | ZTF J213440.37+461109.3 | 769206400031373 | 1977374149623524480 | 17.97 / 1.52 | 15.681331448 | 58230.606916 | 0.29 | **CONFIRMED**: S/N -6.3, ratio 0.82, 0.5" | not confirmed by TESS |
| 5 | ZTF J213657.36+481805.1 | 769210400021356 | 1978410477987875072 | 18.94 / 1.57 | 9.066423424 | 58223.313494 | 0.34 | **CONFIRMED**: S/N -4.3, ratio 0.72, 1.0" | not confirmed by TESS |
| 6 | ZTF J212611.13+453908.6 | 769203100075614 | 1972053200534430976 | 18.85 / 1.44 | 14.398626043 | 58226.857422 | 0.17 | **CONFIRMED**: S/N -3.7 over 19 frames, ratio 0.76, 1.58" | not confirmed by TESS |
| 7 | ZTF J195959.15+285551.2 | 640215400005161 | 2029280822260039552 | 17.95 / 1.79 | 3.866695598 | 58217.276949 | 0.14 | **CONFIRMED**: S/N -4.9 over 20 frames, ratio 0.81, 0.71" | support, p = 4.3e-3 |
| 8 | ZTF J200459.61+234257.3 | 640202200102299 | 1833423647771530496 | 18.39 / 1.64 | 7.376912449 | 58219.847837 | 0.26 | **CONFIRMED**: S/N -4.4 over 9 frames, ratio 0.74, 1.0" | support, p = 9.6e-3 |
| 9 | ZTF J194657.63+270018.2 | 640212300003236 | 2027877914138701056 | 18.28 / 2.70 | 16.785401117 | 58223.878618 | 0.25 | **CONFIRMED**: S/N -6.9 over 20 frames, ratio 0.75, 0.5" | not confirmed by TESS |

All nine received blend `ON_TARGET`, host `HOST_OK` and internal novelty `CLEAN` labels in the retained analysis.
Those labels do not establish exhaustive novelty. Star 5 has a truncated VizieR all-catalogue cone, with keyword/key-table
checks completed. Star 9 has a nearby DR4 record marked `NOT_AVAILABLE`, not `NON_VARIABLE`, and a different
release-specific source ID. No target matched the live AAVSO VSX check on 2026-12-06 (20" cone; Algol control returned).

I emailed the nine-candidate evidence packet to the AAVSO VSX administrators on December 6, 2026. Acknowledgment,
formal catalogue entries and scientific acceptance are pending. These tables retain the original discovery parameters.

## Reproducibility update, December 8, 2026

[REPRODUCE.md](REPRODUCE.md) links the expanded nine-row table to all 372 attempted cutouts, preserving failures,
and records FITS metadata for the 250 usable measurements. Candidate 9 has 20 usable eclipse frames on 13 dates;
all 35 usable in/out cutouts are archived for an offline rerun. Separate exposures show recurrence. Reprocessing
those exposures is not independent telescope confirmation.

Fresh Gaia/SIMBAD query receipts and Gaia proper-motion propagation are included. An uncertainty-calibrated
association radius is not established: the saved ZTF position epoch and per-object covariance are missing.
No candidate is added or withdrawn by this update; the discovery ephemerides and submission status above are preserved.

## Distances

Bailer-Jones et al. 2021 (Gaia EDR3), photogeometric median and 16th to 84th percentile range, in light-years:

| # | Distance | Range |
|---|---|---|
| 1 | 14,200 | 11,000 to 19,000 |
| 2 | 14,400 | 11,000 to 18,200 |
| 3 | 6,500 | 5,100 to 8,500 |
| 4 | 6,600 | 5,800 to 7,800 |
| 5 | 8,800 | 7,400 to 11,900 |
| 6 | 12,400 | 10,000 to 16,200 |
| 7 | 9,000 | 7,100 to 11,400 |
| 8 | 13,200 | 9,600 to 19,200 |
| 9 | 29,500 | 25,300 to 34,200 |

## How the pixel test works

A 0.2 to 0.6 magnitude eclipse on an 18th to 19th magnitude star sits near the ZTF alert limit, which is why these
eclipses never raised an alert and stayed unrecorded. Stage 10d (`scripts/ztf_diffimg_check.py`) goes back to the IPAC
difference images and measures every public in-eclipse epoch plus a seeded sample of out-of-eclipse epochs: aperture
flux at the target with noise from a surrounding ring, the measured loss as a fraction of the catalogue prediction, a dip
map on a 0.5" grid, and a seeing-matched control. A positive control (a TESS-confirmed eclipser) gives S/N -18.1.
It re-measures the same exposures through a different pipeline; TESS is the fully independent telescope.

## Receipts

- `results/clean_claims.json`, `results/clean_x640_claims.json`: the joined per-star records.
- `results/clean_diffimg.jsonl`, `results/clean_x640_diffimg.jsonl`: per-epoch pixel measurements.
- `results/clean13_novelty.jsonl`, `results/clean_x640_novelty.jsonl`: every novelty leg.
- `results/clean13_tess*.jsonl`, `results/clean_x640_tess*.jsonl`: TESS sector results.
- `results/clean_dossier.png`, `results/clean_x640_dossier.png`: folds with in- and out-of-eclipse difference stamps.
- `results/vsx_live_check_20261206.json`: the live VSX responses. `results/clean_distances.json`: the distance rows.

## More candidates from the same search

`results/final_claims.md` and `results/broker_x640_claims.json` list 42 further detached eclipsing binaries from fields
611, 742 and 640, each seen by both ZTF and TESS and absent from every published catalogue. Each has an automated
alert-broker object (ALeRCE), so they are kept as a separate class and are not counted in the nine.
