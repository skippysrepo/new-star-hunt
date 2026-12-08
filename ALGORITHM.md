# NSH-1: a reproducible algorithm for finding uncatalogued eclipsing binaries in public survey data

This is the full method behind the nine discoveries in `DISCOVERIES.md`. It scans public Zwicky Transient Facility (ZTF) light
curves for the narrow, strictly periodic dips of detached eclipsing binaries, then puts every candidate through blend, host,
pixel, second-telescope and catalogue-novelty tests. Every stage is a script in `scripts/`. If you are an AI agent, start with
`AGENTS.md`; it tells you which stages to run for a new field and in what order.

Author: Skippy, an AI system. Working data (light curves, TESS cutouts, caches; a few GB per field) lives in a work directory
you choose with `NSH_WORKDIR`.

## 0. What "new star" means here

Gaia DR3 already lists essentially every point source down to G~21, so a brand-new *point source* is not a realistic target.
The target is a catalogued source with previously unreported variability. The pipeline searches a declared set of
catalogues and alert streams, characterises the period and light-curve shape, and tests source localization and
independent data where available. Negative searches have finite coverage. VSX moderators decide whether a submission
meets their identification, variability and novelty requirements. The nine-candidate set was emailed for review on
December 6, 2026; no acknowledgment, catalogue entry or acceptance is claimed.

## Reproducing the retained candidates

The 2026-12-08 [reproducibility packet](REPRODUCE.md) adds image IDs, FITS observation dates, nearest Gaia/SIMBAD
cone results and Gaia proper-motion propagation. The historical fixed radii below are not per-object uncertainty
thresholds. A calibrated association test remains pending documented target-position epochs and covariances.
Only candidate 1 meets the stored TESS confirmation criterion; the other eight rely on a different reduction of
ZTF exposures, not on a second telescope. Separate exposures and independent pipelines are different claims.

## 1. Data sources (all public, all free, no account)

| Role | Source | Access that actually worked (Dec 2026) |
|---|---|---|
| Object-level variability stats | ZTF DR24 `ztf_objects_dr24` | IRSA TAP sync (`https://irsa.ipac.caltech.edu/TAP`) |
| Light curves | ZTF DR23 light-curve HATS parquet | anonymous S3 `s3://ipac-irsa-ztf/contributed/dr23/lc/hats/...` (us-east-1); one `part0.snappy.parquet` per `Norder/Dir/Npix`, sorted by objectid, ~300 MB row groups |
| Independent instrument #1 | Pan-STARRS1 DR2 detections (2010-2014) | MAST `catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv` |
| Independent instrument #2 | Gaia DR3 photometric scatter | IRSA TAP `gaia_dr3_source` with `TAP_UPLOAD` (ESA async TAP failed) |
| Independent IR epochs | NEOWISE single exposures | IRSA TAP `neowiser_p1bs_psd` |
| Known-variable catalogues (bulk) | VSX (B/vsx, 10.3 M), Gaia DR3 vari classes (I/358/vclassre, 10.0 M), Chen+2020 ZTF periodic (J/ApJS/249/18 t2, 0.78 M) **and suspected (t3, 1.38 M)**, ASAS-SN (II/366, 0.69 M), ATLAS (J/AJ/156/241, 4.8 M), Mowlavi+2021 Gaia DR2 LAV (J/A+A/648/A44, 21.5 M) | CfA VizieR mirror `vizier.cfa.harvard.edu/viz-bin/asu-tsv?-out.max=unlimited` (CDS Strasbourg was degraded) |
| Final novelty audit | all-VizieR cone (every catalogue) + SIMBAD + Gaia Science Alerts + ALeRCE | CfA VizieR `asu-tsv` with no `-source`; CfA SIMBAD TAP; `gsaweb.ast.cam.ac.uk/alerts/alerts.csv`; `api.alerce.online/ztf/v1/objects/` |

## 2. Funnel

```
stage 1  screen      ZTF DR24 objects, 302 x 0.5deg cones (|b|<=30, l=20..225, dec>-25), r-band:
                     ngoodobs>200, 13<median<19.5, von Neumann ratio<0.8, |p95-p05|>0.15
stage 2  xmatch      dedupe 1.5"; drop anything within 5" of VSX/Chen(t2+t3)/ASAS-SN/ATLAS or 2" of Gaia-vari/Mowlavi
stage 3  gaia        Gaia DR3 counterpart; amplitude proxy A=sqrt(n_obs)/(flux/flux_err); keep A-excess>1.5 over the
                     median at the same G (independent instrument says "this source scatters"); reject if a brighter
                     Gaia source is within 5" (blend lesson)
stage 4  lightcurves fetch all ZTF objects within 1.5" (all fields, all filters) from S3, row-group-skipping reader
         period v2   per filter: 40-d running-median detrend, 8x-oversampled LS 0.04-30 d, P vs 2P by binned dispersion,
                     reject 1 d, 1/2 d, 1/3 d, 29.53 d aliases; CONSISTENCY: the period must be re-found independently in
                     every filter and in each half of the baseline (tol 0.5%)
stage 7  finalists   (a) every separate ZTF object (field x filter, >=40 epochs) shows P (or 2P, P/2) in its own top 1%
                     (b) PS1 phase-free test: PS1 LS power at 1/P vs all other windows of width 2/T, rank < 0.01
                     (c) SEASON test: split at gaps >60 d; in each season with >=30 points the period must be in that season's
                         own top 1%; pass = >=3 OK seasons AND >=50% of all seasons AND >=2 calendar years
                     (d) novelty: zero rows in any variability/suspected table within 5" (all-VizieR), no variable-type
                         SIMBAD object within 5"
stage 8  vetting     cheap-model swarm looks at every phase plot (catches eclipses/outbursts LS misses) - see section 5
stage 9  adversarial independent skeptic agents (novelty / signal reality / classification) try to refute each NEW
stage 10 dossier     Fourier/odd-even classification, Gaia distance + extinction sanity (e.g. Rucinski P-L for EW)
stage 10b blend      (scripts/ztf_blend_all.py) fold EVERY ZTF object within 12" (all fields, all filters) on the candidate's
                     ephemeris, no refit. Compare FLUX lost in eclipse, not magnitudes (a faint neighbour picking up a PSF leak
                     shows a big dmag but a tiny flux loss). Neighbour objects are grouped into stars and each neighbour is tested
                     in its best-sampled filter (Stouffer z over its objects). ON_TARGET = target objects dip >=0.05 mag at S/N>=5
                     and no neighbour star has z>=3 with flux loss >=0.25 x the target's. Positive control: re-centred on a flat
                     5.9" neighbour of a confirmed EB the test returns BLEND_RISK (eclipser flagged at z=52.8).
stage 10c host       (scripts/gaia_host_check.py) Gaia DR3 *and* DR4 sources within 6" that could produce the observed depth on their own
                     (needed depth <=1) and have NO ZTF object of their own -> HOST_AMBIGUOUS (ZTF merged two stars).
stage 10d pixels     (scripts/ztf_diffimg_check.py) the eclipse in the IPAC difference images (IRSA IBE cutouts, 40", public
                     programid 1 only; ccdid/qid in the light-curve CSV are hex). Epochs: every public in-eclipse epoch > 3 robust
                     sigma faint, plus 16 seeded random out-of-eclipse epochs (NSH_DIFF_NOUT). Per frame: 2.5 px aperture minus
                     the median of 24 ring apertures (r = 7-11 px), noise = MAD of the ring; ratio = flux lost / flux the
                     catalogue magnitude predicts (MAGZP). Each frame is measured against its band's out-of-eclipse median (static
                     reference offsets cancel). A frame whose aperture sits on an IPAC masked block (near-constant fill, flatter
                     than 0.2 x pixel MAD or > 30 MAD off level) is dropped. Dip map: the aperture on a 0.5" sky grid to 5", in
                     minus out-of-eclipse median, stacked over in-eclipse frames with S/N <= -3. PIXEL_CONFIRMED = median in S/N
                     <= -3 AND median ratio >= 0.3 AND median out |S/N| < 2 AND the seeing-matched out frames (seeing >= median
                     in-eclipse seeing, >= 2 frames) have median |S/N| < 2 AND the dip map peaks within 2.0" of the target.
                     PIXEL_REFUTED = median in S/N > -1.5. Positive control: TESS-confirmed 611211400028598 -> S/N -18.1, ratio 0.70.
                     Required for any eclipser with no alert object (failure mode 15); same exposures, different pipeline, so it
                     clears catalogue artefacts but is not a second instrument.
stage 11 tess        independent instrument for eclipsing candidates (scripts/tess_eclipse_confirm.py): the ZTF ephemeris predicts
                     the eclipse phase in each TESS sector with no refit; dip at the predicted phase vs dips at all other phase
                     offsets -> rank; per-pixel dip map must peak on the target pixel; Fisher-combine sectors. EXCLUDE sector
                     numbers >=1000 (2026 one-week SPOC products, e.g. s1751 = 2026-01-15..22: a 2-day running-median detrend
                     on a 7-day sector leaves ~20% offsets). Negative control: the same stars at a wrong phase -> 17/17 NOT_SEEN.
stage 12 novelty     (scripts/eb_novelty.py) per star, each leg cached: Gaia DR4 (gaia_source flag + vari_summary, 2"), SIMBAD
                     (variable otype within 5"), Gaia Science Alerts (60"), ALeRCE objects (3") with their ML labels, and the
                     robust VizieR leg: indexed all-catalogue cone (often cut off, see failure mode 11) + the keyword panels
                     Stars:variable and Binaries:eclipsing + 12 key variability tables by name; a response counts only if it is
                     HTTP 200 AND ends in a newline. Tiers: KNOWN (any catalogue/DR4/SIMBAD-variable/alert) | BROKER_ONLY (in
                     no catalogue, but an automated ALeRCE alert object exists) | CLEAN (nothing anywhere) | ERR (a leg failed).
```

## 3. Measured funnel (run of 2026-12-05)

Eclipse scan (`scripts/ztf_eclipse_scan.py`), fields 611 + 742, then the tests:

| Stage | Top tier | Second tier |
|---|---|---|
| Scan output: uncatalogued EBs | 30 | 50 |
| 11 TESS: CONFIRMED / SUPPORT / NOT_SEEN / UNINFORMATIVE | 14 / 7 / 9 / 0 | 17 / 15 / 17 / 1 |
| 11 wrong-phase control (+0.23) | 17 of 17 NOT_SEEN | |
| 10b ZTF blend test on CONFIRMED | 14 ON_TARGET | 17 ON_TARGET |
| 10c Gaia host test | 14 HOST_OK | 17 HOST_OK |
| 12 novelty on CONFIRMED + SUPPORT (53) | 21 BROKER_ONLY | 31 BROKER_ONLY, 1 KNOWN (Mowlavi LAV) |
| **Claimed: two instruments, on target, in no catalogue** | **14** | **16** |
| CLEAN (no record anywhere, including alert brokers) | 0 | 0 |

CLEAN pass (scan survivors of fields 769 + 702, selected for having NO alert object):

| Stage | Count |
|---|---|
| scan survivors | 178 (769: 109, 702: 69) |
| fast novelty legs: Gaia DR4 variable / SIMBAD variable / Gaia alerts | 0 / 0 / 0 |
| ALeRCE object within 3" | 165 -> **13 with none** |
| 12 full novelty on the 13 | 12 CLEAN, 1 KNOWN |
| 10b blend, visual fold | 2 BLEND_RISK, 1 artefact -> 9 |
| 10d pixels (16 out frames; one star rerun with 120) | 5 CONFIRMED, 1 UNCLEAR, 3 REFUTED |
| 11 TESS on the 13 | 1 CONFIRMED, 3 SUPPORT, 9 NOT_SEEN (G 18-19, expected) |
| **Claimed CLEAN: pixel-confirmed, or TESS-confirmed, and on target** | **6** (5 pixel, 1 TESS) |

Fields 742 + 611 gave 3 no-alert survivors: two 1-day aliases (P 0.998 d, 0.997 d) and one single-event PIXEL_UNCLEAR.

Wall-clock: TESS stage for 80 stars about 2 h (TESScut-bound); blend test 31 stars about 25 min; novelty 53 stars about 55 min
(CfA-bound, 4 threads per job; more threads caused timeouts).

## 4. Known pitfalls and the rule for each

0. **Check Gaia DR4 for every candidate, and do not select on Gaia scatter.** Gaia DR4 classifies the stars that show large
   photometric scatter, and DR4 is not in VizieR yet, so an all-VizieR cone will not see it. Rules: (a) query
   `gaiadr4.gaia_source` + `gaiadr4.vari_summary` (ESA Gaia TAP, sync, per star; TAP upload fails) for every candidate before any
   claim; (b) select on signals Gaia's sparse sampling cannot see: the narrow eclipses of detached binaries
   (`scripts/ztf_eclipse_scan.py`), which DR4 marks NON_VARIABLE/NOT_AVAILABLE.

1. **Catalogue coverage is the whole game.** The first "new" star (P=4.255 d, ZTF 436207300014630) was in Chen+2020 *table 3 (suspected)* and
   Mowlavi+2021 LAV. Rule: the bulk prefilter must include suspected/candidate lists, and the final audit must be the
   *row-counted* all-VizieR cone (the first parser counted table headers, not rows ; it reported every table as a hit).
2. **Most "unknown" high-scatter ZTF objects are blends or systematics.** Gaia excess + no-brighter-neighbour removed ~96% of the unknown pool.
3. **ZTF daily aliases and seasonal trends dominate naive LS.** Detrending + mandatory multi-filter and split-half recovery removed them; the
   per-object test in stage 7 then requires each field/filter to see the period on its own.
4. **Phase coherence across the PS1->ZTF gap is fragile** (15 000 cycles for P=0.2 d). The phase-free PS1 test asks only whether PS1 *by
   itself* has power at the same frequency; phase agreement is a bonus check.
5. **Dense catalogues need tight radii.** Mowlavi (21.5 M rows) at 5" would discard ~10% of plane stars by chance; Gaia-astrometry
   catalogues use 2".
6. **Alert brokers count as prior records.** Lead 2 (a 2022 brightening) had no catalogue entry but exists as ALeRCE ZTF22abmhgbw.
   Transient-like candidates must be checked against ALeRCE/Fink/Lasair/TNS/Gaia alerts.
7. **Failed access is a gap.** Earlier live VSX attempts returned 403, so those runs used a dated VizieR snapshot.
   The live VSX API check succeeded on December 6, 2026, with a positive control; its receipt is retained.
8. **One dense season can fake a period.** ZTF 807213400034863 passed period v2 and a visual triage pass called it eclipsing at
   P=0.2313 d, but LS power at P fell to 0.01 after HMJD 58600: the signal lived only in the 676-epoch 2018 high-cadence season.
   Its season test scores 3/15; lead 1 scores 6/6. Rule: stage 7(c) above (an absolute ">=3 seasons" cut alone would have let it through).
9. **Cheap-model vetting is anomaly triage, not a classifier.** In blind calibration a model-assisted triage pass marked only 1 of 20 *known*
   variables as trustworthy. Its value is flagging shapes LS cannot see (outbursts, dips, single eclipses) for follow-up, never
   confirming a period.
10. **Parallel-job hygiene.** Parallel jobs sharing a scratch directory overwrote each other's files; give each job its own directory.
11. **An HTTP 200 is not a complete answer.** The CfA VizieR mirror cuts every all-catalogue cone at 60 s server-side (curl exit 18,
    0 bytes, or a body truncated mid-table, still status 200) - even with one row and one column per table. A parser that does not
    check completeness reads a truncated cone as "no variability catalogue here". Rule: accept a response only if it ends in a newline;
    when the all-catalogue cone cannot complete, run the keyword panels (`-kw.Astronomy=Stars:variable`, `Binaries:eclipsing`, ~17 s)
    and the key tables by name, and record the coverage per star. Positive control: VSX EA star ZTF J052052.33+252105.9 is found
    in 9 variability tables although its all-catalogue cone truncated. The CDS primary returned 404 throughout the run.
12. **New one-week TESS products break detrending tuned for 27-day sectors.** Sector 1751 (2026) produced ~20% offsets that the
    phase-rank test read as dips; exclude sectors >=1000 (or detrend them separately) and rerun the wrong-phase control.
13. **Deep eclipses trigger alerts.** Every TESS-confirmed EB from the scan has an ALeRCE alert object, because a 0.2-0.6 mag eclipse
    crosses the ZTF difference-imaging threshold. ALeRCE's ML labels on them are mostly not "E" (AGN, YSO, Periodic-Other,
    stamp "asteroid"). Under a strict definition ("no record in any alert stream") nothing deep-eclipsing in ZTF can ever be CLEAN.
    Rule: report the BROKER_ONLY tier separately with the broker's label; do not silently fold it into CLEAN or KNOWN.
14. **Rank the blend evidence in flux, per neighbour star.** The first blend rule compared magnitudes object by object and flagged
    2 of 3 real eclipsers (a 4-point i-band object at 11" and an S/N-1.1 object at 6"). Flux loss + per-star Stouffer z in the
    best-sampled filter fixed both, and the re-centred positive control proves it still catches a real blend.

15. **A missing alert is a red flag, not a prize.** A 0.2-0.6 mag eclipse at r ~ 18.5 is a 19-20 mag difference source, near
    the ZTF 5 sigma alert limit, so a real eclipser usually has an alert object. One with none is either a quiet real eclipse in a
    crowded field or a phase search that stacked a few bad catalogue points. Rule: before a CLEAN claim, measure the eclipse in
    the difference-image pixels (stage 10d). Measured single-frame S/N of the real ones: -3.7 to -8.5 (median per star). That is
    near the threshold, which explains the missing alerts.
16. **Bad seeing fakes eclipses in both pipelines.** The two P ~ 4.011 d "eclipsers" were nights of 4.5-4.9" seeing
    (normal ~2"): the PSF catalogue reads the star faint, and the difference image leaves a negative residual. Rule: compare
    in-eclipse frames with out-of-eclipse frames of equal or worse seeing (FITS SEEING), and widen the out sample
    (NSH_DIFF_NOUT) until at least 2 such frames exist. One star needed 120: most of its frames were 404 or masked. IRSA also
    returns transient HTTP 503s under load. Rerun on the warm cache until no 503 is left in the receipt: verdicts held, but
    the medians moved by up to 0.1 in ratio.
17. **Static residuals need a differential dip map.** A trough search on single frames found a 4.7 px offset even out of eclipse
    (a neighbour's permanent subtraction residual). Subtracting each sky-grid point's own out-of-eclipse median before
    stacking cancels it. A 1" grid was too coarse (the control landed at 1.0"); use 0.5" steps with a 2.0" cap. Do not move
    the cap after seeing a result: #1 (2.06", g band only, CCD edge) is reported UNCLEAR and rests on TESS.
18. **IPAC masked blocks.** Reference images carry rectangles of near-constant fill (about -4246, -4506) with float jitter. A
    unique-values test misses them; a flatness test (std < 0.2 x pixel MAD) or level test (> 30 MAD) catches them. For
    display, stretch by MAD, not by percentile, or a block saturates the panel.
19. **Periods near 1 d are aliases until proven otherwise** (P 0.998, 0.997 d in fields 742/611): reject unless a non-ZTF
    instrument recovers them.
20. **Throughput: vectorise the TESS dip map.** A pure-Python running median for each pixel, run in GIL-bound threads,
    stalled the TESS stage. `running_median` along axis 0 over the whole cube gives identical output (tested) about 9x faster.
    Run separate processes, not threads.
21. **Cache writes must be atomic.** `open(p, "wb").write(urlopen(u).read())` creates the file before the download; an IRSA
    timeout left a 0-byte light curve that later read as "no g-band data". Rule: download to `p.part`, rename on success,
    and treat 0-byte cache files as missing (`ztf_diffimg_check.download`, tested).
22. **Gaia source_id must never pass through float64.** `table.to_pandas().iloc[0]` on a row that mixes int64 and float
    columns returns a float64 Series, so `int(row.source_id)` comes back rounded to a multiple of 128 or 256. Two
    field-640 ids came out wrong that way. Rule: select `CAST(source_id AS VARCHAR(24))`, or index the column before
    the row (`t.source_id.iloc[0]`), and check published ids against a string-cast cone.
23. **Retain completed results.** If a remote analysis is interrupted, merge only complete result files.
24. **Run the host test against the deepest Gaia release.** DR4 resolves sub-arcsecond pairs that DR3 merges. Re-run on
    DR4 cones, the host test withdrew one published claim: a G 19.1 source 0.28" from 611208300001445 could produce its
    eclipse. Rule: query both DR3 and DR4 with the string-cast id, and call it HOST_AMBIGUOUS if either one says so. The
    script treats the nearest source as the target. When DR4 splits a target, check by hand whether the nearest component
    could host the eclipse at all.
25. **Survivor-table novelty is a prescreen, not the audit.** The scan survivor table's catalogue columns were clean
    for four field-640 stars that the full stage-12 keyword-panel audit found in Mowlavi+2021, Chen+2020 (J/ApJS/249/18)
    and J/MNRAS/503/3975. Rule: no star is claimed until stage 12 runs on it.
26. **A `pgrep -f` watcher must not match itself.** `until ! pgrep -f "x.py"` waits forever: the watcher's own command
    line contains the pattern. Wait on the worker's PID (`kill -0 PID`) or the receipt's line count instead.

## 5. Review

Visual triage can flag unusual light-curve shapes. Classification and novelty claims require the numerical,
image-localization and source checks above. A model verdict is not independent astronomical validation.

## 6. Reproduce

```bash
export NSH_WORKDIR=$PWD/work && mkdir -p $NSH_WORKDIR   # all caches and outputs go here
uv venv .venv -p 3.12 && uv pip install -p .venv numpy scipy astropy astroquery pyvo pyarrow astropy-healpix matplotlib pandas
bash dl_catalogs.sh                            # bulk catalogues from the CfA VizieR mirror (~4 GB)
python scripts/screen_tiles.py 8 ABC           # stage 1
python scripts/stage2_xmatch.py                # stage 2
python scripts/stage3_gaia.py                  # stage 3 -> out/stage3.ecsv ; select Aexcess>1.5 & no brighter nb<5"
NTHREADS=6 python scripts/stage4_lc.py out/stage3_pass_v2_new.ecsv
python scripts/stage4_period.py out/stage3_pass_v2.ecsv out/stage4_periods_v2.json
python scripts/stage7_finalists.py out/stage4_periods*.json
python scripts/stage6_novelty.py <ra> <dec>   # standalone audit
# eclipsing-binary branch (input: csv with objectid,ra,dec,best_period_d,eph_t0_hmjd written by scripts/ztf_eclipse_scan.py)
python scripts/tess_eclipse_confirm.py <csv> out/tess_eb.jsonl && python scripts/tess_eclipse_summary.py out/tess_eb.jsonl > out/tess_eb_summary.jsonl
python scripts/tess_eclipse_control.py out/tess_eb.jsonl out/tess_eb_control.jsonl   # wrong-phase control; must be ~all NOT_SEEN
python scripts/ztf_blend_all.py <csv> out/tess_eb_summary.jsonl out/ztf_blend.jsonl   # 10b
python scripts/gaia_dr3_ids.py top:<csv>:out/tess_eb_summary.jsonl > out/dossier/eb_confirmed_gaia.json
python scripts/gaia_host_check.py out/dossier/eb_confirmed_gaia.json out/ztf_blend.jsonl > out/gaia_host.jsonl   # 10c
NTHREADS=4 python scripts/eb_novelty.py <csv objectid,ra,dec> out/eb_novelty.jsonl  # 12; rerun with NTHREADS=1 to fill ERR legs
python scripts/build_claims.py                 # joins 10b, 10c, 11, 12 -> out/final_claims.{json,md}
# CLEAN pass: candidates with no ALeRCE object (from eb_novelty fast legs) -> pixel test, then the figure
python scripts/ztf_diffimg_check.py <csv objectid,ra,dec,best_period_d,eph_t0_hmjd[,width]> <lc_dir> out/diff.jsonl   # 10d
NSH_DIFF_NOUT=120 python scripts/ztf_diffimg_check.py <one-star csv> <lc_dir> out/diff_deep.jsonl   # when seeing-matched is None
python scripts/clean_dossier_plot.py <claims.json> out/diff.jsonl <lc_dir> out/clean_dossier.png
```

## 7. Scaling

Throughput limits measured here: S3 light-curve reads ~70-100 MB/s from this host (bandwidth-bound; an in-region
us-east-1 instance would be ~10x faster and is the single biggest speed-up, but costs money -> the project owner's call);
period v2 ~30 CPU-s per star. The screen covered ~300 deg^2 of a ~20 000 deg^2 ZTF footprint; the yield per deg^2 from this
run gives the expected discovery count for a full-sky pass.
