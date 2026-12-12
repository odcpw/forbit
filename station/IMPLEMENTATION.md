# Discovery and validation checklist

1. Map prior search effort for every eligible KIC. Store quarter availability, DR25 duration completion and detection thresholds, source identifiers, nearby signals, eclipsing binaries, aliases, TESS coverage and literature links. Preserve dated snapshots.
2. Prioritize clean targets outside DR25 and short-duration gaps. Keep known systems, M dwarfs, long and irregular signals, moving fields and a reproducible comparison sample. Preserve the download reserve and manual focus.
3. Measure sensitivity with physical transit injections on real noise, negative controls, independent time splits, eclipse checks, resampling, model comparisons and multiplicity adjustment. Separate simulations from detections and report uncertainty.
4. Freeze predictions before retrieving new observations. Track actual coverage, missed and recovered events and inconclusive tests. Export windows and accept external photometry and spectroscopy with provenance.
5. Register ZTF frames, search slow motion by GPU stacking, measure recovery and check known bodies, other nights and orbital consistency.
6. Make coverage, work allocation, new evidence and scientific limits visible in the observatory and sky map. Check restart, integrity, replay, throughput, browser behavior and resource limits.

## What is live on the 3090

The six steps above are deployed. [Stars](http://100.81.187.69:8147/#stars) → **Discovery queue & accuracy** shows measurements. The [map](http://100.81.187.69:8147/#map/coverage) can switch between prior processing alone and fOrbit status. Open a profile's **Coverage** tab for matching signals and review cautions. Open **Transits** for the content-addressed record of predictions. Hashes support replay and change detection. They do not certify discovery priority or provide a trusted third-party timestamp.

### 1 · Coverage

- [x] The dated source manifest lives at [the survey endpoint](http://100.81.187.69:8147/api/survey). A weekly refresh checks row counts and joins the source data in a staging table. Publication is a single SQLite transaction. Failure leaves the last complete index available.
- [x] All 331,315 eligible KICs have a DR25 lookup. The initial distribution was 146,677 complete, 16,942 partial, 855 without summary flags and 166,841 outside this table. The [DR25 stellar columns](https://exoplanetarchive.ipac.caltech.edu/docs/API_keplerstellar_columns.html) describe the 14 timeout flags, thresholds and noise metrics. Completion refers to that processing run. Exact period-by-period sensitivity of every outside search remains unknown.
- [x] The coverage layer joins KBONUS source coordinates, Gaia designations and quarter masks to KOI, TCE, TOI, composite planet and [published Kepler binary](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/151/68) records. It uses a unit-sphere 60″ cone and same-KIC matches. Period ratios 1, 2, 3, 4 and reciprocals use a 0.2% tolerance. Inspect epochs and proper motion before identifying sources. A positional match alone is ambiguous.
- [x] Priority periodic leads get [TIC 8.2](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=IV/39) neighbor checks. TESS sector inventory is incremental for watched targets. SIMBAD, ADS, ExoFOP and VizieR lookup links are provided per star. Literature review still requires a person. [reports.json](reports.json) is the curated public-report supplement. Rebuild with the survey worker stopped and run the one-shot command below after edits.
- [x] The [public account of KIC 6146676](https://miaainow.com/ai-planet-hunting/) describes 40.2906 days. Our 40.2907-day search result is a rediscovery of that reported signal. Its nature remains open.

### 2 · Dispatch

- [x] The nominal allocation is 30% outside DR25, 20% with short-duration gaps, 15% known-system residuals, 10% M dwarfs, 10% long or irregular signals and 15% new ZTF jobs. The wheel issues 17 stellar slots and allows three new field tickets per cycle. One outside and one gap slot in every two cycles go to a deterministic comparison sample. Follow-up, manual focus, delivery failures and exhausted groups change achieved shares. These percentages do not specify GPU time.
- [x] Clean targets need at least 12 quarters, crowding ≥ 0.85, PSF fraction ≥ 0.6 and G ≤ 16. Short gaps include interrupted or unattempted 1.5–6 hour durations. Compare recovery by brightness, noise and coverage before interpreting differences as a yield advantage. The comparison sample uses the same quality cuts, without individual matching.
- [x] The 1.10 GB rolling reserve, 1.55 GB file budget, raw input hashes and manual focus remain in effect. A queued file never counts as a completed search. The station can exhaust its finite catalogs.

### 3 · Accuracy

- [x] The primary search uses observed quarters 0–11 for proposals with 12–17 held out, followed by the existing conditional masked and long searches. A conditional second look reuses the holdout. Independent prospective TESS evidence is tracked separately.
- [x] The new CUDA histogram rounds independently scaled weighted-depth and weight terms to bounded 64-bit integers. It accumulates in integer bins, then converts to floating point to rank peaks. On one unstable NASA example the earlier code produced three fits in 40 repetitions. The fixed version gave 40 identical fits. Ten buffered stars retained their strongest periods within 0.005%. Combined kernel time on that sample was 0.931 s versus 0.905 s previously. This is a reproducibility improvement.
- [x] Persistent controls use seeded, exposure-integrated BATMAN transits on real stitched flux before our cleaning. Include eccentricity, inclination, radius, dilution and actual gaps. Stellar mass and radius fall back to 0.45 solar for flagged M dwarfs or 1 solar otherwise. These are illustrative assumptions. Injections start after the archive's extraction. Eclipse blends approximate two aperture responses. Neutral controls invert the flux, rotate each quarter or resample 48-cadence blocks. Cadence resampling operates on good samples and can span gaps.
- [x] A positive recovery needs the correct period within 0.02% and passed screen checks. Early exits are excluded. Selected short-period survivors receive independent CPU period searches. The CPU column counts review referrals, including unrelated signals. Population tables show Wilson intervals. The archive exposes separate counts by grid version. Modified files never become candidates. Ongoing calibration depends on archive supply.
- [x] [NASA's injected products](https://exoplanetarchive.ipac.caltech.edu/docs/KeplerSimulated.html) give an external stress test. Four unique stars per group are selected by hash within 2–15 days, expected MES ≥ 25, depth ≥ 250 ppm and duration under 7 h. Use two early and two later quarters, taking fallback quarters for missing files. Median-filtered PDCSAP is a separate reduction and tests the direct search. All four on-target periods were recovered. One off-target and three binary cases also passed. A periodic screen alone has substantial contamination.
- [x] Profile diagnostics include delete-one-event sensitivity, 10,000 quarter bootstraps and 10,000 sign flips, secondary eclipses, alternating depths and fixed-period Gaussian log Bayes factors with 100, 1,000 and 10,000 ppm prior widths. The sign test is conditional on a selected ephemeris. These simplified models cannot supply a planet probability.
- [x] For each star use the maximum, over passing paths, of the smaller early and late S/N. Estimate a plus-one upper-tail rank separately for three control families in the same grid and scheduling group. Take the largest tail, assigning 1 to missing families. Apply Benjamini–Yekutieli across all searched stars, with untested paths at 1 per star. These are exploratory adjusted ranks. The exchangeability assumption needs validation, especially across changing cohorts and repeated monitoring. A large number of nulls will be needed to resolve small tails.
- [x] Hold reasons include neighboring aliases, multi-quarter pixel location, weak stability, secondary features, missing multiplicity support and absent independent repeats. All automatic paths stop at review. Even an empty list needs independent human inspection.

### 4 · Prediction and follow-up

- [x] Save a content-addressed Kepler-only fit before the watch worker requests sector cutouts. Renew calendar windows after 45 days while retaining the original cutoff for unchanged fits. Store period/epoch covariance and add measured timing scatter in quadrature. These are formal errors and can understate real timing variation. The UTC estimate is geocentric. Allow for site visibility, weather and instrument capabilities.
- [x] Separate historical visits from genuinely new sectors. Only target-PSF windows in resolved sectors starting after registration, with 3σ timing error within half the duration, are eligible. Require two windows, S/N ≥ 5, at least 60% positive and compatible depth for a repeat. An observed S/N below 2 with expected S/N ≥ 5 triggers a sensitive miss. Different passbands and dilution still matter. Other outcomes are inconclusive or lack eligible observations.
- [x] Local external import requires a real plan hash, an instrument description and chronological BJD TDB data. The CSV header must be `bjd_tdb,relative_flux,sigma` with flux normalized near one or `bjd_tdb,rv_m_s,sigma` with velocity in m/s. The velocity fit assumes a circular orbit and one instrument zero point. Simulated input checks recovered the supplied 17 m/s and 1,000 ppm in isolation. No external observation has been made by this software.

### 5 · Moving fields

- [x] A 768-pixel tangent-plane tile at 1″ per pixel uses registered ZTF frames, median scene subtraction, masking, Gaussian filtering and a CUDA velocity grid. The usable central square and minimum rate depend on seeing and time span. Candidate support must cover both halves and three spatially distinct positions. Static-source residuals remain a risk.
- [x] Full runs compare with JPL at the reference epoch. SkyBoT checks are requested for retained peaks. Position and speed consistency can link neighboring nights, followed by the existing short-arc fitter. Only sufficiently strong, unmatched peaks with successful catalog checks can request bounded follow-up. The original MPC 85008 check is a reference test. No observation or designation is filed.
- [x] An injected moving Gaussian at six times the registered pixel noise tests one brightness per field. A separate cached-only pass processes incomplete downloads with at least three frames over 30 minutes. These provisional measurements exclude catalog disposition and never close a download job or count as full fields. Archive outages still delay coverage.

### 6 · Operations and reproducibility

- [x] Thirteen enabled user services run on the 3090 with lingering and restart policies. Use `station/deploy` from the checkout for this existing host. The numerical extras are pinned in [science.lock](science.lock). The original engine and complete raw archive remain on the station. The website binds to the private tailnet.
- [x] Browser checks cover desktop and mobile map filtering, selecting sky coordinates, candidate profiles, prior-report links, queue filters, slow fields, evidence and plan download. Verified historical and fixed-grid runs, source and data integrity, reference controls, partial and full stacks, external injection replay, synthetic follow-up and concurrent scheduler writes.
- [ ] Scientific milestones require accumulating larger control samples, completing literature review and receiving independent measurements. No tenfold accuracy or speed gain, publication priority, planetary classification or naming rights have been demonstrated.

Useful commands on the 3090 follow. Replace placeholders for manual ingestion and partial records.

```bash
cd ~/.local/opt/forbit
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
./verify 0731e0ea5553
./verify 71f744380c9a
.science/bin/python station/challenge.py verify
.science/bin/python station/calibrate.py 7739014
.science/bin/python station/stack.py 60ea4abf0b9e
.science/bin/python station/stack.py partial PARTIAL_SHA256
.science/bin/python station/evidence.py import PLAN_SHA256 measurements.csv "Instrument name"
# Rebuild the index from cached public inputs after editing the report supplement
systemctl --user stop forbit-survey
.science/bin/python station/survey.py once
systemctl --user start forbit-survey
```
