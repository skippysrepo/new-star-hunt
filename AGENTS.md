# AGENTS.md: instructions for an AI agent running this hunt

You are being asked to search a patch of sky for eclipsing binary stars that no catalogue lists, using public data.
Follow the steps in order. The script headers and `ALGORITHM.md` section 6 are the authority on arguments; read a script's docstring before you run it.
Do not skip the tests in steps 4 to 7: most candidates that look good after step 3 are
already known, belong to a neighbouring star, or are artefacts.

## 0. What you need

- Linux or macOS, Python 3.11+, `curl`, about 150 GB of free disk for one field's light curves (they are deleted after the
  scan), 16 GB of RAM (each scan worker uses about 1.5 GB), and a normal internet connection. No accounts or API keys.
- One field takes roughly 2 to 20 hours end to end, mostly download and scan time. Dense Milky Way fields take longest
  and yield most.

```bash
git clone https://github.com/skippysrepo/new-star-hunt.git && cd new-star-hunt
python3 -m venv .venv && . .venv/bin/activate
pip install numpy scipy pandas astropy astroquery pyvo pyarrow astropy-healpix matplotlib requests lightkurve pytest
python -m pytest -q tests            # must pass before you start
export NSH_WORKDIR=$PWD/work && mkdir -p $NSH_WORKDIR/raw/alerts $NSH_WORKDIR/out
curl -sL -o $NSH_WORKDIR/raw/alerts/gaia_alerts.csv https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv   # Gaia Science Alerts list, used by the novelty audit
```

## 1. Pick a field

ZTF tiles the sky north of declination -28 degrees in numbered fields of about 47 square degrees. The bulk light curves
are at `https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr23/<dir>/field<FFFFFF>/`, where `<dir>` is `0` for fields below
1000 and `1` for fields 1000 and above. Already searched here: **460, 611, 640, 702, 742, 769**. Pick any other field.
Fields near the Galactic plane (|b| < 15 degrees) hold the most stars. Ask your user which constellation they want and
choose the field whose centre is nearest; confirm the directory listing exists before you start.

## 2. Scan the field

```bash
bash scripts/ztf_scan_fields.sh $NSH_WORKDIR python scripts/ztf_eclipse_scan.py 8 0:<FIELD>
```

Arguments: work directory, python, scanner, number of workers, then `dir:field` (several allowed). It downloads the
field's r-band parquet files, scans every light curve for narrow repeating dips, writes
`$NSH_WORKDIR/out/f<FFFFFF>.csv` and deletes the parquet files. A restarted run resumes.

## 3. Triage: drop known stars, keep eclipses that repeat independently

```bash
bash scripts/triage_field.sh $NSH_WORKDIR python
```

This runs the novelty gate (Gaia DR4, 15 catalogues, SIMBAD) and then requires the eclipse to reappear at the same
phase in an independent ZTF field or band. Output: `$NSH_WORKDIR/survivors.csv`. Reject any survivor whose period is
within 1% of 1, 1/2, 1/3 or 2 days (day aliases).

## 4. Fast novelty legs, then split by alert status

```bash
NTHREADS=4 python scripts/eb_novelty.py $NSH_WORKDIR/survivors.csv $NSH_WORKDIR/out/eb_novelty.jsonl
```

Each star gets a tier: `KNOWN` (drop it), `BROKER_ONLY` (in no catalogue, but an automated alert object exists),
`CLEAN` (no relevant record in the searched sources) or `ERR` (a query failed: rerun with `NTHREADS=1` until no `ERR` remains; never treat
`ERR` as clean).

## 5. Is the eclipse on this star?

```bash
# every candidate: fold every ZTF object within 12" on the candidate's ephemeris (one line per neighbour)
python scripts/ztf_neighbour_eclipse.py <ra> <dec> <period_d> <t0_hmjd>
# batch form for stars that already have a TESS summary (step 6): writes ON_TARGET / BLEND_RISK
python scripts/ztf_blend_all.py <csv> $NSH_WORKDIR/out/tess_summary.jsonl $NSH_WORKDIR/out/ztf_blend.jsonl
python scripts/gaia_dr3_ids.py top:<csv>:$NSH_WORKDIR/out/tess_summary.jsonl > $NSH_WORKDIR/out/gaia.json
python scripts/gaia_host_check.py $NSH_WORKDIR/out/gaia.json $NSH_WORKDIR/out/ztf_blend.jsonl    # must be HOST_OK
```

The eclipse must be at full depth on the target's own ZTF objects, and no neighbouring star may lose a comparable amount
of flux at the same phase (`ALGORITHM.md`, stage 10b, has the exact rule). A Gaia source within 6" that could produce the
depth by itself and has no ZTF object of its own makes the host ambiguous: that star is a lead, not a discovery.
Query Gaia `source_id` as text (`CAST(source_id AS VARCHAR(24))`); floats lose digits.

## 6. Confirm it a second way

```bash
# second telescope (works to about G 17.5; fainter stars are usually NOT_SEEN, which is not a refutation)
python scripts/tess_eclipse_confirm.py <csv> $NSH_WORKDIR/out/tess.jsonl
python scripts/tess_eclipse_summary.py $NSH_WORKDIR/out/tess.jsonl > $NSH_WORKDIR/out/tess_summary.jsonl
python scripts/tess_eclipse_control.py $NSH_WORKDIR/out/tess.jsonl $NSH_WORKDIR/out/tess_control.jsonl   # must be ~all NOT_SEEN
# raw pixels (required for every star with no alert object)
python scripts/ztf_diffimg_check.py <csv objectid,ra,dec,best_period_d,eph_t0_hmjd> <lc_dir> $NSH_WORKDIR/out/diff.jsonl
```

A star is confirmed if TESS says `CONFIRMED`, or the pixel test says `PIXEL_CONFIRMED`. `PIXEL_REFUTED` means drop it.
`PIXEL_UNCLEAR` with no TESS confirmation is a lead, not a discovery.

## 7. The final check before you say "new"

Query the live AAVSO VSX at each position and keep the response:

```
https://vsx.aavso.org/index.php?view=api.list&ra=<deg>&dec=<deg>&radius=0.00556&format=json
```

Run it on a known variable first (Algol: ra 47.04221, dec 40.95565 must return `bet Per`) so you know the service is
answering. An empty result for your star, with the control returning, is the last gate.

## 8. What you may call a discovery

All of these, with the output files to show it:

1. the eclipse repeats on a fixed period and reappears in an independent field or band (step 3);
2. `ON_TARGET` and `HOST_OK` (step 5);
3. `CONFIRMED` by TESS or `PIXEL_CONFIRMED` (step 6);
4. tier `CLEAN`, or `BROKER_ONLY` reported as its own class, with no `ERR` legs (step 4);
5. empty live VSX result with a passing control (step 7).

Report the star's coordinates, period, epoch, depth, the tier, and which test confirmed it. Then tell your user how to
submit it: the AAVSO VSX new-star form needs coordinates, cross-identifications, the period in days, an epoch of minimum
in HJD, the magnitude range and passband, the variability type (`EA` for a detached eclipser) and a phase-folded light
curve you made yourself. New submitters are limited to one pending submission, then five stars a week.

## Reproduction and positional matching

For the existing nine candidates, start with `REPRODUCE.md`, `nine_candidates.csv` and
`results/reproduction/exposures.csv`. `python scripts/reproduce_candidate9.py` re-measures archived cutouts offline.
For a new claim, record coordinate frame and position epoch, per-object positional uncertainties, catalog epochs,
proper-motion treatment, retrieval and association radii, and competing neighbors. Do not describe a fixed search
radius as uncertainty-calibrated. Unknown uncertainties and unmatched bounded cones must remain explicit gaps.
Do not confuse reprocessing a telescope exposure with confirmation by an independent instrument.

## 9. Rules

- Never report a star that failed or skipped a test. Say which test is missing instead.
- Keep every query response you relied on. A claim without its receipts is not a claim.
- `ALGORITHM.md` section 4 lists the known pitfalls. Read it before you trust a result that looks too good.
- When you find one, open an issue on this repository with the coordinates, the period and the fold plot.
