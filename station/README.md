# fOrbit on 3090

[Observatory](http://127.0.0.1:8147/) · [Fresh sky](http://127.0.0.1:8147/#fresh) · [Star observatory](http://127.0.0.1:8147/#stars) · [Sky map](http://127.0.0.1:8147/#map) · [Search log](http://127.0.0.1:8147/#log) · [Follow-up](http://127.0.0.1:8147/#follow)

The links above are local examples. Running the server directly binds it to loopback. The dedicated station service units set `FORBIT_DASHBOARD=tailscale` and resolve the host's own private address and DNS aliases at startup. Use that address instead of loopback when accessing the station remotely. Run `FORBIT_DASHBOARD=tailscale python station/dashboard_address.py` on the station to print its URL. Anyone permitted to reach that port by the tailnet can read reports. The only scheduling action is **Focus star**. A same-origin JSON request from the private dashboard prioritizes that target in its program and requests full archive follow-up. Any tailnet user with access to this service can use that action. There is no public tunnel, automatic submission, external AI service or stored family information. Survey requests go to the respective public archives. The original laptop terminal runs independently. Its local review marks stay local.

The illustrated planet and sky on the home page are artwork. The map uses Three.js camera projections of sky directions, with [bright-star data](https://github.com/ofrohn/d3-celestial) under the [bundled terms](../web/public/stars-license.txt), [KBONUS-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg) catalogue positions and measurements from the first ZTF exposure in the selected field. Track markers use UTC exposure midpoints. The chart is angular and combines different observation dates. It does not give present-day ephemerides, stellar distances or photos of planets. For performance the map lists the latest 20,000 reports plus the selected record and two reference fields. Search older observations in the log. The two dashboard plots are explicitly labeled reference data.

## Discovery lab

[Lab](http://127.0.0.1:8147/#lab) shows private evidence packets and a rolling 24-hour activity summary. Kepler counts require a nonzero period search. Alert counts use arrival time, which can be much later than observation. Other counters show rows returned by prefiltered catalogue queries or distinct sector, detector and peak combinations for TESS. The same star can enter multiple surveys.

The low-priority `forbit-lab` worker schedules independent queues in the station database. New catalogue pages are spaced at least five minutes apart. Each page contributes at most three orbital fits or six photometry targets. The archive stores input hashes and the lab retains page boundaries, selection counts, code snapshots and evidence packets. The 120 GiB station reserve applies. Archive failures back off and remain visible. A completed screen is only a reason to inspect the measurements.

* **Dark companions.** Starting with [Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) orbital solutions, screen for a faint secondary, blending, scan-angle and annual aliases. Subtract the tentative parallax bias. The adverse mass estimate lowers the angular axis by three standard errors, raises parallax and period by three standard errors and uses the lower primary mass estimate. It assumes a dark companion and ignores covariance. It has no calibrated confidence level. Fit individual transits with a 0.03 mas noise floor, test 12,000 circular frequencies from 10 to 6,000 days, then refine competing eccentric fits. The visit deletion diagnostic freezes both models. Missing epoch data, rival fits or poor residuals prevent a clean review.
* **Infrared.** Sample [AllWISE and NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html) fields. The first contains ELG-1 for recovery. Subsequent fields follow a sky spiral. Require photometric quality, a red W2−W3 color and an isolated match after projecting Gaia positions to 2010.5. W2 history can reveal variability. Independent W3 images and a photosphere model remain essential.
* **Fading stars.** Screen Gaia variability summaries, verify DR4 identifiers and inspect Gaia bands and [ASAS-SN Sky Patrol](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) light curves. Group visits by day. A disappearance flag requires a stable baseline on at least 30 nights and at least four subsequent nights with limiting magnitudes a magnitude deeper than baseline spanning 14 days. This selection misses stars absent from the input catalogues. Inspect pixels, seasonal gaps and blends. Credit the specific survey releases in any subsequent work.
* **Transit and motion checks.** Freeze the first TICA screen for each detector peak. Remove its cadences before detrending both [TESSCut](https://mast.stsci.edu/tesscut/) apertures. Repeated depths trigger a 90″ [SIMBAD](https://simbad.cds.unistra.fr/) and [VSX](https://www.aavso.org/vsx/) neighborhood check, plus period and harmonic refits in up to two earlier sectors. Refits are exploratory. A catalogue neighbor may be unrelated. Kepler packets inherit the statistical and pixel checks. Motion packets retain sky matches and night links. Fields without common usable sky are recorded as exclusions.
* **Benchmarks.** The [ELG register](https://github.com/pharaouk/elg-discoveries/tree/e7979cab7d6e7055d04fdad2d736f58349cc0229) preserves the authors’ dispositions separately from 12 implemented checks. Eight use ESA Gaia/DPAC measurements from the ELG bundles and [Pinho’s epoch cache](https://github.com/rpinho/gaia-dr4-dark-companion-scorecard/tree/787228fe7e596a6f2914fa4a9a364c538fcace7c), two replay [Skydex photometry](https://github.com/macrogrants/skydex/tree/cc63203f9abc15be12977732317c7da14f573b58) against conservative stellar fluxes and two check catalogue limitations alone. These development examples cannot measure unbiased accuracy. The remaining 38 have registry entries only.

When ESA DataLink is unavailable the companion worker checks the [DR4 Golden Sample](https://cdn.gea.esac.esa.int/Gaia/gdr4/_readme.txt) for epoch astrometry (G < 16). It examines every file in the source's HEALPix region, validates byte ranges against a common ETag per file and checks exact integer source IDs. The cached Arrow file preserves the selected CCD columns and a manifest of the byte ranges and SHA-256 digests used to extract them. Missing or inconsistent data leave the job pending. Both routes use Gaia observations, so agreement with a published Gaia solution cannot supply independent confirmation.

Infrared registration uses a free Gaussian initialized at the target and the brightest nearby pixel. A clipped, ambiguous or failed centroid leaves the offset unavailable and the review on hold. Fixed-position fluxes and sky checks remain available in the saved packet.

### Companion follow-up

Passing first fits wait in the Lab queue. The worker checks each exact source ID against a pinned copy of the [Gaia DR4 black-hole register](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_bh_two_body_orbit.html). Matches, including refuted systems, become references. An empty result leaves publication history open. The packet links to its original fit by hash.

An adverse mass estimate of at least 2 M☉ triggers the following checks. This cutoff allocates follow-up time and does not establish a mass confidence limit.

* Repeat the frequency search four times, each time omitting a different quarter of the ordered visits. Each fit needs a mass estimate of at least 2 M☉, no orbit flags and no more than 0.15 cycle of drift across the original baseline.
* Use the astrometric orbit to predict line-of-sight motion at the [Gaia velocity epochs](https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/). Fit only systemic velocity and the choice of reflection. Flag possible double lines. Require eight valid observations, a full cycle of time coverage, predicted variation with weighted squared signal-to-noise of at least 25, nominal χ² per degree of freedom at most four and improvement of at least 25 over constant velocity. These are diagnostic cuts. Both measurements share the Gaia mission.
* Check the [Gaia eclipse table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html). Compare the motion of the centre of light with a simple main-sequence luminosity model for a single companion and for an equal pair, using mass exponents from 2.5 to 5. Evolved stars, blends and other triples can evade this test.
* Search APOGEE DR17 and LAMOST DR5 within 4″ of the J2000 position propagated using Gaia proper motion. Repeat observations within 1″ are leads for independent verification. Identity, timing, velocities and the literature still require manual review. Missing evidence blocks specialist handoff.

For overlapping TESSCut footprints the repeat check requires exactly one file for the original sector, camera and CCD. An ambiguous match or insufficient clean data leaves the result on hold.

**Field checks.** For an unregistered orbit that passes the velocity screen, the next queue checks [Gaia mass provenance and warnings](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html), photometric stellar models, other published solutions and neighbours. Refit the velocity amplitude after leaving out each observation. An extreme nominal residual sum (χ² upper tail below 0.01) is a review warning. It ignores correlated errors and uncertainty in the astrometric orbit. The Gaia models use related data.

Check up to eight evenly spaced available TESS sectors, using one detector per sector and two apertures. Use the Gaia eclipse period when available. Otherwise search 0.4–4 days in the first usable sector. Freeze the first sector's epoch and duration too. In each later sector require three events, a positive depth in at least 70% of events and a mean depth exceeding five event-based standard errors in both apertures. Report half-phase depths and the offset of positive light in a local difference image. This is a screen for short-period alternatives, with sensitivity to contamination, saturation, pointing changes and timing drift. A null result cannot exclude a binary. The original and follow-up holds apply cumulatively.

### Volunteer pilot and review

Choose an orbit in **Reference checks** and download **Volunteer kit**. Share only the intended public-data kit. The recipient can inspect the code and run one finite CPU job offline with Python 3.11+, NumPy and SciPy. Return only `result.json`. On the station, validate a returned file from the installation directory with

```bash
.venv/bin/python station/lab_review.py accept /path/to/result.json
```

The station repeats the calculation against its original task. Exact agreement at the stored precision counts once per task. A discrepancy needs manual investigation, including possible differences across numerical libraries. This pilot measures reproducibility and adds no net compute capacity. It opens no public listening port and accepts no executable uploads.

**Evidence** downloads the measurements, references, software hashes, unresolved checks and proposed review route. A private reviewer still needs to check literature, survey rights and identity before choosing any recipient. The [ExoFOP guidance](https://exofop.ipac.caltech.edu/tess/candidate_help.php), [MPC reporting rules](https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/reporting-observations/) and VSX are class-specific references. The service cannot send or submit anything.

### Specialist review

Lab's Kepler prefilter is conservative triage. It requires at least two distinct quarters, every measured image offset below 2″, an odd/even depth difference below 3σ, Gaia DR3 RUWE below 1.4 and a secure flat bottom in both windows. Both exposure-integrated trapezoids use the original period and phase. The flat fraction must exceed 20% after removing any one quarter and after subtracting twice the quarter jackknife error. These are local review preferences. They can exclude real grazing planets and cannot exclude all binaries. See [Gaia DR3 binary detectability](https://arxiv.org/abs/2404.14127). The search keeps every original detection. An uncertain shape stays in research. The model comparison also runs on held targets.

A low-priority worker checks Gaia DR3 by exact ID, SIMBAD within 10″, VSX within 60″ and the ExoFOP community list by TIC. It caches source hashes for a week and retries failures after an hour. Missing data, uncertain identities, catalogue conflicts and public reports block shortlisting. The manual links cover aliases, ADS and the open web. A public report for a target without timing establishes only prior attention. A historical TESS signal cannot count as a prospective repeat.

The [Gaia DR3 proper motions](https://gaia.aip.de/metadata/gaiadr3/gaia_source/) in mas/year set the positions for KBONUS-BKG v1.0 (effective epoch 2011.3558 inferred from 16 exact source matches) and J2000 catalogue queries. Ignore the inconsistent FITS proper-motion units. Require a fresh positional check if the input product changes. The SIMBAD and VSX links use the same propagated J2000 center as the automatic searches. A changed Gaia center invalidates both dependent checks. A single ordinary stellar, low-mass or high-proper-motion label within 2″ passes the SIMBAD positional check only. Uncertain classifications, invalid coordinates, multiple matches and displaced sources stay on hold. An empty cone cannot establish novelty.

The ordinary Kepler handoff requires a survey-wide adjusted result and prospective, host-resolved TESS repetition. A separate, precommitted experiment can replace the prospective check for a private measurement request. If even the most permissive Benjamini–Yekutieli rank is unresolvable, the experiment can support that request only with a matching search period, at least 100 comparable stars per noise family and zero equal or larger scores. An informative statistical failure, timing mismatch, sensitive miss, ambiguous model, unresolved shape or other veto still blocks. This exception never changes the survey statistic or authorizes a discovery claim.

On the 3090, use the local operator commands in `~/.local/opt/forbit`. Only internal-review cases can be staged. Lab's **Required before contact** shows the lane-specific checklist. Record two distinct reviewers, a checked independent reproduction ZIP and its SHA-256, the strongest objection, a discriminating measurement, one recipient, the concrete research question, remaining uncertainty, a private evidence URL and a cited finding for every manually verified check. Human sign-off requires actual inspection. The program checks completeness and identity, and cannot validate the truth of a written attestation, the recipient's expertise or access rights to a private link.

```bash
umask 077
.venv/bin/python station/expert.py queue
.venv/bin/python station/expert.py form PACKET_DIGEST > review.json
# Complete and inspect the form locally.
.venv/bin/python station/expert.py stage review.json
# Review the files in the printed directory. Approve only that exact bundle.
.venv/bin/python station/expert.py approve BUNDLE_DIGEST
# After a separate manual exchange, record it locally.
.venv/bin/python station/expert.py record BUNDLE_DIGEST contacted "date and reference"
```

Staging writes a short draft, evidence, a figure and a checksum manifest in the station's private expert directory. Kepler staging adds the archived replay and cross-check files. PNG rendering uses `rsvg-convert`. Other lanes require a reviewed PNG and independent evidence supplied by the operator. Changed evidence or files invalidate a pending draft. Approval requires a draft less than a week old and interactive re-entry of the single recipient address. A second reviewer name is an attestation, not authentication. Only one approval per lane and target is permitted, including revised packets. Check aliases across programmes manually. Record subsequent exchanges with `reply`, `correction` or `closed`. No command uploads, publishes, sends mail or creates a public link. Keep the operator's review form and correspondence private.

### Independent photometry

A separate custodian provides the SHA-256 of a complete, previously unseen photometry CSV. Agree on instrument, inclusion and data quality before anyone inspects the signal. Record the following fields in a private JSON file. Set `mode` to `post-registration ground` or `withheld archive`. Supply `kic`, `instrument`, `archive_reference`, `custodian`, `localization_evidence`, `independence_evidence`, `sha256`, and attest `independent_nights` and `unseen_complete_series` as true only after checking provenance. Existing Kepler and TESS analyses cannot be recycled. The station cannot verify honesty, off-site data selection, astrophysical identity or independence from timestamps alone.

```bash
# One commitment per KIC. Record it before receiving or unblinding the series.
.venv/bin/python station/replication.py lock PREDICTION_DIGEST provenance.json
# Only the exact CSV with columns bjd_tdb,relative_flux,sigma can be scored.
.venv/bin/python station/replication.py reveal COMMITMENT_DIGEST series.csv
```

Require a fitted prediction, timing covariance, baseline on both sides and at least ten usable events separated by at least a day. Test every eligible event at fixed phase. The one-sided exact sign test assumes independent nights with probability of a positive depth at most half under the null. Test number i spends 0.01 / (i × (i + 1)), summing to at most 1% over commitments under those assumptions. Also require S/N ≥ 8, depth consistency within three errors and 20%, and no five-error outlier. Systematics or shared night-to-night bias can invalidate the sign test. This controls a particular replication experiment, not astrophysical false positives. No automatic release exists.

### Recovery and detailed fits

[Download the standalone benchmark](http://127.0.0.1:8147/api/benchmark) or use [the source](benchmark/README.md). The low-priority `forbit-investigate` service runs both detectors on the frozen data, prioritizes KIC 8805426 and 6271633, and processes new infrared review cases. Input and software hashes key the cached results. The station keeps its original reference engine pinned. The benchmark uses public targets only and has no private data dependency.

After the two focus targets, reviewed Tier 2 outside-DR25 and short-duration gap targets take priority in the follow-up queue. For each matched stellar model, fit exposure-integrated limb-darkened transits and diluted luminous eclipses at P and 2P. The binary mass ratio approximates the radius ratio. Fit two-minute phase bins on early quarters only and evaluate the locked predictions at every later timestamp. The depth uncertainty uses relative quarter noise and event scatter. The 24 rotations per circular shape use real cadence times and planet-subtracted quarter residuals.

An additional sensitivity check starts from each circular fit. At a fixed eccentricity of 0.25, test planetary arguments of periastron of 90° and 270° and binary arguments of 0°, 90°, 180° and 270° at both periods. Compute the secondary phase with [batman](https://lkreidberg.github.io/batman/docs/html/tutorial.html). These local fits probe duration and secondary timing, with detached orbits required. See [Santerne et al. on eclipsing false positives](https://arxiv.org/abs/1307.2003). The grid is deliberately sparse and does not cover all blends or eclipse geometries.

Choose the planet on training data. The margin is the late noise-weighted squared error of the strongest binary minus that of the planet. Reconsider all competing binaries after deleting each late quarter. Both the original circular comparison and the expanded check require a margin of at least 25, a planet fit away from parameter limits, improvement over flat flux and positive margins for every deletion. An incomplete comparison blocks review. These diagnostics reuse the same star and cannot provide calibrated odds.

The infrared check uses masked [unWISE](https://unwise.me/) AllWISE coadds ([Lang 2014](https://arxiv.org/abs/1405.0308)). Lab shows W1 and W3 pixels from the first complete tile in filename order. The stellar fit uses all four WISE bands from that tile for the comparison, with only W1 and W2 used as stellar anchors. Overlapping tiles provide additional vetoes, never extra independent observations. Each W3 cutout gets fixed-aperture photometry and a fixed-position 6.5″ Gaussian fit with a tilted background, positive inverse variance, at least two contributing exposures per fitted pixel and at least 20 usable sky controls. Free centroids measure W1–W3 displacement. An offset above 1.5″ or a material flux disagreement blocks clearance.

Fit a stellar blackbody to [2MASS](https://irsa.ipac.caltech.edu/Missions/2mass.html) JHKs and W1/W2. Profile temperature and scale within Δχ² = 4 of each minimum, then repeat with each anchor omitted. Require the aperture and fixed-profile W3 estimates to exceed the highest resulting continuum by five nominal errors. A warm component is descriptive. The 10% error floor and Gaussian width are sensitivity choices. Missing aperture, atmospheric, extinction and bandpass corrections limit precision. See [WISE photometric calibration](https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/sec4_4h.html). The coadds share WISE exposures with the discovery catalogue. Independent imaging is still required.

## Fresh sky

[Fresh sky](http://127.0.0.1:8147/#fresh) displays observation age separately from collection time and service health. All three new workers run independently of the historical queues. The newest public data can already have been searched. No absence of a match establishes novelty.

- **Alerts** samples [ALeRCE ZTF](https://alerce.readthedocs.io/en/latest/apis.html) single-detection asteroid classifications and [Fink Rubin](https://api.lsst.fink-portal.org/) faint trails every 90 seconds plus request time, with backoff on failures. It reads at most 250 and 300 entries per head query respectively. During quiet ZTF polls it also fetches one older page from the current or preceding UTC date, up to page 96. Broker delays, ranking changes and missed alerts are possible. Times use UTC for ZTF and convert Rubin MJD TAI to UTC. Scores are broker outputs. A three-position straight-line test prioritizes possible linkages, with no orbit claim. At most one [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) check per minute uses I41 or X05. An empty response is a failed check. Keep the raw broker row, query and SHA-256 for each entry. Unchecked, unlinked rows expire 30 days after receipt.
- **TICA** checks all 16 detector listings in the newest ordinary sector on [MAST](https://archive.stsci.edu/hlsp/tica) about every 30 minutes. It samples the first 80 rows via verified HTTP byte ranges. It tries each detector's newest exposure first, then the latest day of listed cadences and finally older gaps. The two-hour, 40-minute and 20-minute grids interleave detectors within each pass. Older gaps cannot spend the last 1,168 strip credits. The final 16 are reserved for the newest exposures on all detectors. Each successful strip or failed attempt costs one strip against a rolling 3 GiB payload budget. Directory metadata is separate. About 1.55 GB of pixels are retained. A current listing match does not imply good pointing, complete coverage or a recent upstream release.
- **Photometry** follows sky coordinates in the calibrated image headers, measures two apertures, removes a common trend and launches the 3090 period search after 56 frames spanning more than three days. Astropy remeasures strong peaks and requires repeated dips in both apertures. Rescans compare overlapping data. Early sparse cadence, crowding, detector systematics and binaries can all give convincing periods. Spacecraft times are approximate for this purpose. Use independent barycentric follow-up for timing. These screens do not enter the Kepler accuracy or prospective evidence counts.
- **Replay** opens the report via the Evidence link. On the station, run `~/.local/opt/forbit/verify <digest-prefix>` to validate the archived sources, compressed photometry and repeat the GPU/CPU screen with installed code. The exposure URL, byte-range SHA-256, times and detector are retained even after pixel cache eviction. This checks the saved photometry forward. Repeating pixel extraction requires the original bytes. Archive modification times do not establish first public availability.

### Private sky sweep

The lab shows a dated research snapshot. It cannot enqueue candidates, change search weights or contact anyone. The retained Kepler cache is a selected sample. Its survival fraction is unsuitable for estimating sky-wide rates.

From the station root with the science environment, use a new private directory for each sweep. Keep the report inputs off the public web root.

* Run `python station/sky.py DIR/sky.jsonl` for a one-pass CPU search. Each screen retains its original digest. The masking and proposal rules are identical across programs. Only one early peak reaches the later quarters. An additional eclipse or a strong harmonic merits investigation but does not establish a binary.
* For TESS, `tess.json` maps a lab target to its packet digest, lead, available sectors and sector-to-cutout hashes. Run `python station/field_check.py DIR RAW --prepare` and retain the printed hash **before** acquiring extra sectors. Record every result from `check_extra` in `extra`, including the cutout hash. Use `--replay HASH` with all original files to reproduce the three-sector fits and additional measurements. Two sampled events allow a period proposal. Three are required for a depth comparison. Each repeat requires at least 75% positive dips, half to twice the median measured depth and a peak within 1.5 pixels. These are field-level consistency checks.
* `python station/sky_report.py DIR` assembles a completed snapshot, including alert rows from `track_review.snapshot`, ground-dip IDs and Gaia tables, the development audit and TESS reservation. It atomically replaces the private lab summary. Keep the original inputs and the snapshot together. The site shows a summary and never serves the reserve roster.
* For the development audit use `python station/benchmark/eclipse_audit.py UNPACKED_REPLAY_KIT LLC_CACHE comparison.json`. For the separate TESS reserve use `python station/benchmark/tess_reserve.py METADATA_DIR reserved.json` with the [MIT two-minute lists](https://tess.mit.edu/public/target_lists/target_lists.html), [TOI dispositions](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html), [Villanova binary catalogue](https://tessebs.villanova.edu/) and prior station positions. Sector lists establish planned coverage only. Run `verify` with current exposure data before any future test. A partial reservation remains closed. A TESS result cannot validate the Kepler implementation.

## Observing programs

Open [Stars](http://127.0.0.1:8147/#stars) and search for a KIC number or planet name. The leaderboard prioritizes periodic evidence and then isolated events. The numbers are signal-to-noise ratios, never planet probabilities. In-app alerts and the latest processing state refresh every 15 seconds. The browser remembers which alerts were opened. A star can appear in one primary program and on the watchlist.

The five cards show completion of the original stellar profile groups and watchlist. The scheduler uses separate coverage cohorts and keeps a dispatch history. See [the implementation checklist, evidence rules and replay commands](IMPLEMENTATION.md). The [search coverage map](http://127.0.0.1:8147/#map/coverage) contains the entire eligible catalog. The 20,000-row limit applies to the observation chooser. The older KOI and M-star profile classifications remain frozen. Weekly coverage snapshots update cross-matches independently.

**Timeline** shows observation windows and available timing residuals from Kepler. BKJD is BJD in TDB minus 2,454,833 days. A measured timing offset requires a local fit with S/N at least 5. Timing scatter alone does not establish an additional planet. **Transits** projects up to 50 future centers per signal within 60 days. The calendar approximates geocentric UTC and omits local visibility. Registered plans add formal timing errors and suggested observing windows. **Evidence** includes nearest catalogue stars, brightness, data exports and the next scheduled archive check. The nominal depth limit scales the scatter in three-hour bins by 7 divided by the square root of five. Correlated noise makes that estimate optimistic. Use the injection results as an additional diagnostic.

The original outside-DR25 and short-gap slots first try the clean group. Tier 2 keeps the catalogue vetoes and minimum 12 quarters, with G ≤ 17, crowding ≥ 0.75 and PSF fraction ≥ 0.40. Known hosts keep their own priority. A depleted programme may borrow a slot from another group. The screen control comparison retains the original dispatch cohort when available. For general and red-dwarf targets below PSF fraction 0.20 a stable SHA-256 selection leaves about one in ten at their original priority. All others remain searchable with a 12-point penalty. This changes the order and selection function. A DR25 gap does not establish novelty.

## How a star gets to the review list

1. The pinned 606,900-row KBONUS source table yielded 331,297 eligible rows. Require a KIC light curve with PSF measurements in at least four early and two later quarters. Rank coverage, crowding, PSF fraction and brightness. The broad sample deprioritizes known KOI and DR25 event targets. The program catalogue also preserves historical targets and reference stars. This selection favors well-measured stars. Many stars have already been searched by others.
2. Reuse a verified local file when available. Otherwise fetch the start of each light curve, beginning with four requests in parallel and normally allowing up to eight. Reduce concurrency on network errors and back off when the archive asks. Verify the primary and stitched FITS checksums and hash through the final stitched block. Clean with FrankenNumPy in a separate namespace. The original reference engine stays pinned.
3. The RTX 3090 folds early observations into 1,024 phase bins at six trial durations. The first pass uses [cubic frequency spacing](https://www.aanda.org/articles/aa/pdf/2014/01/aa20860-12.pdf) rounded to the original 400,000-period grid. Screen 48,000 periods from 0.7 to 60 days and revisit 24 peak neighborhoods at full resolution. This can miss peaks between samples. Astropy refines six proposals on unbinned early data. For strong signals, fit the period and epoch using a trapezoid integrated over the exposure. Freeze these predictions before scoring later quarters. If rejected, repeat after hiding the strongest early events, keeping the later measurements unchanged. The second pass adds false-alarm opportunities. With sufficient coverage, use 7,200 initial trials and 24 neighborhoods from 60 to 300 days. Require at least three individually supported early dips and check subsequent fixed windows. A single late event needs S/N of at least 8. Check catalogued aliases before scheduling a deep check.
4. Promote signals with fitted S/N at least 9, early and later event S/N at least 5, at least five events in each split, at least 60% positive later dips, stable depth within four combined errors, later depth at most 3% and duration at most 15% of a period. The short-period screen also checks for smooth variability, half-cycle brightening, alternating depths and possible secondary eclipses. These vetoes can reject genuine signals. An independent hash sample selects about 1% of the rejected searches for audit. Insufficient data and modified inputs are separate. No threshold is a planet probability.
5. The confirmation worker obtains the complete file, checks the stitched prefix against the first pass, and runs the full CPU search and [original vetting rules](../README.md). Its blind grid ends at 25 days. Longer periods and masked signals can remain GPU-only leads. Dense GPU refits of the same measurements are computational checks. An alternate period is not an independent detection. The CPU period and new candidate GPU alternatives receive separate KOI and DR25 alias checks. Before an alternate can trigger new pixel requests, the station also tests for smooth variability, half-period brightening, alternating depths and secondary eclipses on the unmasked data. Recheck aliases, variable stars and literature manually before asserting novelty.
6. Follow-up measures outside-minus-inside flux in the original Kepler pixels, preferring actual target coverage. For new leads it also checks up to four directly targeted files when available. A simple positive-light centroid can be biased by blends, clipping, pointing and noise. See [NASA difference image diagnostics](https://exoplanetarchive.ipac.caltech.edu/docs/API_tce_columns.html). A [TESSCut](https://mast.stsci.edu/tesscut/) check measures a small aperture at the predicted times in the first available sector. Contamination, timing drift and sparse events can obscure a signal. Neither check establishes planetary status.
7. Before specialist consideration, the Kepler review repeats two checks on the original stitched curve. After masking the primary transit, early quarters select one secondary phase and duration. The later quarters test that same prediction. A second dip at event signal-to-noise ≥6 early and ≥3 late triggers a hold. A wide-aperture depth exceeding 1.5 times the PSF depth at signal-to-noise ≥5 early and ≥3 late also triggers a hold. The measurements use matched cadences, local baselines on both sides and at least five events across two quarters per window. Missing coverage blocks clearance. The cutoffs are screening heuristics. A hot planet can also show a secondary eclipse, and some binaries show only one eclipse. See the [Kepler DR25 Robovetter](https://stdatu.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/Thompson_2018_ApJS_235_38%281%29.pdf#page=38).
8. **Discovery queue & accuracy** counts only new simulations tested with the current vetting code after the CPU search returned a period within 0.02% of the injected period. The synthetic blend generator deliberately makes the wide-aperture signal three times deeper. These results cannot estimate the prevalence of real planets. For an observed signal, a successful follow-up must also match its period and transit phase before the candidate can move to internal review.

The sparse-event search compares six durations between 2.04 and 21.6 hours. It checks both shoulders and repeats the score after dropping the deepest point. The additional aperture measurement shares pixels with the fitted light curve. Pair aliases must be consistent with gaps in the actual coverage. The review filter downranks frequent dips and times shared with other recently profiled stars. This is an exploratory screen with selection effects. The raw events remain in the first-pass report.

For priority targets Discovery Watch requests all available 9×9 [MAST TESSCut](https://mast.stsci.edu/tesscut/) images. It measures a blended aperture and estimates source contributions using fixed-width Gaussian profiles at catalogue positions with a background plane. These estimates can fail in crowded fields. A Kepler-only timing fit fixes the prediction for TESS. With no periodic prediction, the worker checks for isolated TESS dips and tests available Kepler pair aliases. The first inventory of an ordinary watch target records coverage only. Added sectors trigger analysis. Priority targets are revisited daily, or every six hours when covered by the latest or preceding TICA sector. Cutouts for those sectors are refreshed as they grow. Ordinary targets are revisited every thirty days, subject to archive and queue delays. The search uses existing observations and does not control a telescope.

The GPU runs sign-reversed controls and injects 250–5,000 ppm boxes into early observations. Recovery means one of six peaks lies within 0.02% of the injected period. These per-star tests share noise, favor the selected sample and do not estimate planet occurrence, final accuracy or false-discovery rates. The streaming worker accrues one second of calibration allowance per nine seconds of science scanning, with a five-second cap. One background control can use that allowance even with a full buffer. CUDA calls share the station lock. Modified data are excluded from sky, observation and review counts.

For offline comparisons, `station/recovery.py` uses a fixed manifest of KIC IDs, program names, known signals and complete-file SHA-256 hashes. It times 20 cached screens and tests 40 separate stars with artificial transits or inverted flux. Here, recovery requires the selected period to be within 0.02% and pass the primary early and late checks. This differs from the live calibration metric above. The verifier selects the saved grid version for each report. Old reports use the original dense search.

## Kepler download buffer

The user service `forbit-buffer` keeps a 1.10 GB rolling reserve of verified stitched observations in `station/prefetch` under the data directory. It budgets at most 1.55 GB of file payload, including pending requests at maximum size. It pauses at 120 GiB free space. The [Star observatory](http://127.0.0.1:8147/#stars) shows the number of ready targets, concurrent requests and disk use under Search performance. Values are decimal GB. A download only counts as a scan after the separate screen worker records a result.

During initial fill the screen worker takes a sample once per minute. Focused stars skip that wait. At the reserve level it processes the oldest ready files as new ones arrive. A minute without a new file releases the reserve. A depleted buffer cannot replace a missing archive. Download duration is recorded when the producer retrieves the file, excluding time in the queue.

The producer checks the FITS headers and data, writes temporary files and renames them atomically. The filename records the completion time, KIC number, download duration and SHA-256. The consumer verifies this hash before processing, commits the result or retry, then unlinks the queue entry. A restart skips already committed jobs. The shortlist and full archive are separate. Stopping only the GPU workers leaves the downloader running until it reaches its cap.

### Parallel requests and transfer measurements

Discovery Watch fetches two sectors concurrently and assembles the results in sector order. The Watch, Lab and confirmation workers share three TESScut slots with at least half a second between request starts. Other Lab hosts have separate clocks. Cache hits spend no network allowance. HTTP 429 and 503 responses put the affected host on cooldown. The ZTF scheduler is unchanged.

For an explicit station-side experiment, run `.venv/bin/python station/reserve.py trial` then restart `forbit-buffer`. Normal survey jobs supply the observations. The windows use 8, 10, 12, 12, 10 and 8 slots, with warmup before each and at least 20 accepted files over at least 75 seconds. The downloader goes back to eight while waiting for those exact stars to clear the buffer. Read `station/download-trial.json` in the data directory. An error cancels the experiment. A larger cap requires a gain above 10% in both comparisons of nonempty searches/hour, at most 30% worse worst-window p95 latency and at least 5% higher combined rate than the smaller chosen cap. Short windows alone give no guarantee of sustained throughput.

### GPU diagnostics and the larger evaluation panel

Open **Stars → Discovery queue & accuracy** for the background workers. Each shortlisted star also has a **Coverage** tab. The normal and long-period branches are tested separately. Only the masked normal branch reapplies the original primary mask.

* `forbit-resample` fixes the selected period, epoch and duration. In each temporal split it computes inverse-variance weighted box depth against local sidebands, divided by its nominal independent-noise error. The statistic is the lower split score. CUDA rotates standardized residuals within quarters or resamples circular 48-sample blocks within quarters, with 65,536 draws per family. Blocks follow available cadence order and can span gaps. A second CUDA stream replaces the predicted windows in its donor pool with contiguous off-event blocks drawn within the same quarter. The mask extends 0.75 durations plus half a cadence on either side. Matching random shifts and blocks then receive a box at the measured training depth. This reduces self-interference but can retain other signals or mismodel a varying transit. The inverted observation is one diagnostic. Each conditional tail uses (exceedances + 1) / (draws + 1). This tests sensitivity at a selected ephemeris, skips the period search and retains real signals in the resampled data. Keep it out of the survey-wide BY correction, approval process and external claims.
* To replay a current report offline on the station, use `.science/bin/python station/resample.py verify DIGEST` with the digest under `coverage.resampling` from `/api/star?kic=KIC_NUMBER`. The report records its input, code and draw hashes. A changed implementation requires the matching archived version.
* `forbit-panel` freezes a public catalogue roster in `station/panel/` under the data directory. It excludes the 12 pilot hosts. Each star has at least 12 catalogue quarters. Single-KOI and binary periods are 1.2–7 days. The four disjoint groups contain 300 confirmed hosts, 300 false positives, 200 eclipsing binaries and 200 comparison stars matched to confirmed hosts by magnitude, quarters, crowding and PSF. A comparison star may contain an unknown signal. Prior survey overlap is counted separately. Every fifth host per group is reserved, keeping matched pairs together. These public targets are not a blind independent replication.
* Each active host supplies four standard long-cadence Kepler files, two from Q9–11 and two from Q12–14. This comparison does not measure long-period or full KBONUS-BKG completeness. Check each FITS checksum over the entire padded HDU, including when a separate DATASUM is missing, and pin the resulting SHA-256 values. Compare the station and reference box search on observed, block-noise, injected planet and binary cases using the [pilot scoring rules](benchmark/README.md). One download can overlap one evaluation. Detector checkpoints are keyed by the roster, code, inputs and seed. Counts reflect completed pairs only. A coverage failure on pinned data or two matching sets of missing quarters (HTTP 404) is recorded as an exclusion for this evaluation version. Checksum errors, disconnects, rate limits and detector failures stay pending with backoff across restarts. No replacement is drawn. The status file shows counts by reason and class and identifies the prior version supplying verified completed pairs. Case groups share hosts, so never pool the intervals. The expanded evaluation cannot authorize specialist contact.

### Period-search controls

**Short-period research** runs separately on CPU. The [method guide](benchmark/METHODS.md) covers search assumptions and reproduction. The Stars page serves the study through `/api/methods-kit`. Its report belongs to the exact original replay ZIP. Use `.science/bin/python station/fresh_validation.py` to check current exposure and sample size from a read-only catalogue snapshot. `--freeze` refuses an underpowered roster and can write a new lock only once. The 48-star double-injection exercise is permanently excluded from the real trial. The study cannot change the production detector.

**One-use timing validation** ran on 13 December 2026. Keep the live limit at 50 ppm. The [locked protocol](benchmark/holdout.json) yielded 25 versus 24 real recoveries in 59 usable hosts and 171 versus 177 injected recoveries in 197 hosts. Of the 60 reserved confirmed hosts, 59 had appeared in ordinary station screening. The unscreened comparison could never attain the specified significance. The reserve is spent. `blind_timing.py` preserves the original worker and has no promotion path.

Before freezing any **new** panel, run `.science/bin/python station/timing_preflight.py --policy FILE --gain 0.05 --loss 0.01` with a fresh manifest and prospective assumptions. Here 5% gains and 1% losses are examples. The command reads prior screening exposure and fails when either primary comparison lacks power. Calculations assume independent hosts, ignore other vetoes and assume all stars are usable. Plan for coverage losses and reserve the clean sample before routine screening.

The Stars page links to the [CPU replay](benchmark/REPLAY.md) at `/api/recovery-kit`. To rebuild from the archived receipts, run `station/release_benchmark.py OUT --development` in the station science environment. Use that kit's `replay.py --offline --rank --cache PATH` on the development cache and save its JSON under the station data directory at `timing-trial/<development_digest>.ranking.json`. Run `station/release_benchmark.py NEW_OUT` with a new output directory. The resulting ZIP and companion JSON are installed as `timing-trial/replay.zip` and `timing-trial/replay.json` after checking both splits.

**Triple follow-up** compares exact Gaia IDs with [Doos's 339-source Zenodo table](https://doi.org/10.5281/zenodo.25047082), including the 11 December erratum in the interpretation. A missing match leaves other catalogues and literature unchecked. The Lab view keeps this annotation separate from the archived review. Run `.science/bin/python station/triples.py REVIEW_DIGEST` for a listed system with four suitable TESS sectors and Gaia orbital and single-lined spectroscopic fits. The test compares constant-period predictions with [light travel timing](https://academic.oup.com/mnras/article/513/3/4341/6564734) from the fixed spectroscopic orbit under two mass assumptions. [TESSCut times reference the CCD centre](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview). The code projects the Earth position onto the target direction after removing that correction and includes a two-second floor for residual timing uncertainty. Results are exploratory. No outreach or automatic classification is enabled.

**Paired timing experiment.** Run `.science/bin/python station/timing_trial.py` from the installed station with the completed evaluation panel and the usual single-threaded BLAS settings. This finite job reads cached files, skips the reserve and uses the existing GPU lock. It changes only the allowed early timing correction from 50 to 200 parts per million in a private module. Both arms start at the same original box fit. The full original measurement and verdict must match the archived case before saving a pair. It resumes by host and publishes a local report only after reproducing panel totals. Added and lost passes are tabulated separately by class, with exploratory two-sided exact paired tests. Confirmed targets informed development and injected cases share hosts. Keep results separate by class.

**Long-period calibration.** Use the preprocessed training timestamps to test 48 periods from 60 to 300 days at 32 phases. Count trials with at least three 4.8-hour events, each with four in-event points and two on each side. Freeze a cohort at the first checkpoint with at least 200 training and 80 held-out hosts. Split at the training median. For each resampling family, compare pooled and coverage-matched empirical ranks. At each draw index take one maximum per training star and count strictly above the floor of 1% of (training size + 1) ranked from the top. Ties are conservative. Show the attainable nominal fraction alongside the measured fraction. Intervals use 2,000 whole-star bootstrap replicates conditional on the training sample. Each group needs 100 training and 40 evaluation hosts. Track later held-out arrivals separately against those same frozen thresholds. A coverage split cannot guarantee exchangeability. This diagnostic leaves live cuts and the earlier tail model intact.

The Stars view shows follow-up diagnostics from completed control records. The Lab worker compares random and selected extreme trials separately and identifies which held-out stars contribute most to each excess. Omitting the top three is a sensitivity check only. The official sample stays intact. After panel completion, `/api/panel-misses` lists missed confirmed and injected signals with their target periods, recovered periods, vetoes and paired baseline outcomes. These diagnostics leave the reserved sample and live search thresholds untouched.

The low-priority `forbit-nullsearch` service samples verified incoming files before looking at their search outcomes. It excludes manual focus, known-planet subtraction and curves without enough data in both splits. The first experiment pins at most 2,400 hosts in `station/null-search` under the data directory. It caps cached inputs at 13 GB and checks for 140 GiB free and a GPU temperature below 80 °C before each host. It requests no new observations. Progress survives restarts at host boundaries.

Each star supplies 64 quarter rotations and 64 circular 48-sample block resamples of standardized flux after preprocessing. Times and per-cadence uncertainties stay fixed. The resampling methods run in separate nonblocking streams in one GPU context. The station lock covers at most one pair of 4,096-period tiles per fold launch. Both ranges use the normal quantized CUDA histogram and the 24 local refinements. Scores are maxima on the refined neighborhoods, which include the selected coarse peaks. One preselected draw per family plus the strongest draw in each range get CPU refits, the conditional masked search, the long-period check and later-quarter tests. Overlapping selections run once. CPU audits stop before the catalogue veto. Only preselected audits count toward the random pass count.

These controls are conditional on the available hosts and preprocessing. Search maxima are distinct from the final pipeline statistic. Unrefitted draws are unclassified. Neither the maxima nor the selected CPU results enter the survey multiplicity correction, live candidate selection or specialist queue.

For each cohort, family and period range, reserve roughly one quarter of hosts by a deterministic hash. With at least 100 training stars and 40 held-out stars, fit a generalized Pareto distribution to training excesses above the 95th percentile and check the predicted exceedance rate at the training 99th percentile. A 95% bootstrap interval resamples entire held-out hosts. Agreement there cannot validate extrapolation to survey-wide thresholds. See [Süveges on extreme-value assessment of periodogram peaks](https://academic.oup.com/mnras/article/440/3/2099/1077179) for background.

To reproduce a complete host, use the digest printed after its KIC in `journalctl --user -u forbit-nullsearch` and run `.science/bin/python station/nullsearch.py verify DIGEST` from the installation directory. The verifier checks the frozen input and implementation, then repeats the CUDA sweeps and CPU audits. The dashboard reads `/api/survey` under `null_search`.

## Private research checks

The [Lab](http://127.0.0.1:8147/#lab) shows these diagnostics separately from the review queue. None can approve a candidate or send mail.

* `forbit-coincidence` compares supported Kepler periods within 1° every 20 minutes. It bounds timing drift across the mission, checks integer and 3:2 aliases and compares event depths where both light curves have measurements. It also compares review targets with the [Kepler eclipsing binary catalogue](https://doi.org/10.3847/0004-6256/151/3/68) and [NASA KOI epochs](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html). The 256 shifted phases estimate accidental matches conditional on these periods and positions. They cannot establish causation.
* `forbit-brighten` looks for recurring low-amplitude pulses in the rolling Kepler buffer. It uses the existing CUDA lock, grid and quality cuts. Upward clipping and missing quarters can hide real signals. Later quarters and ordinary aperture flux must corroborate a proposal. Results live in `station/brightening`, with up to 3 GiB for repeat evidence. This worker yields during blind scoring. For recent repeats the timing worker fits three successive Lomb–Scargle modes on early data and remeasures later windows after each subtraction. These exploratory diagnostics reuse observations and do not establish significance.
* From the installation directory, `.venv/bin/python station/recheck.py 5612106531573025920 J044744.00+810349.1 J044900.16+812920.7` replays the pinned velocity and infrared inputs for the current packets and refreshes the displayed snapshot. Earlier reports remain under `station/rechecks` by digest. Time blocks and image splits test sensitivity within a data source.
* The one-off `station/blind_noise.py` trial compares the frozen reference forecast with a host-specific forecast for the first-stage 99th percentile. Four preliminary draws set each host's bin. Twelve further draws score the forecasts. `station/blind-noise-v1` holds the plan, inputs, roster, scores and report. Running the same version again with the science environment resumes the existing trial. It cannot supply another blind sample. Missing groups or a failed check block promotion.

## Moving objects

The CPU scans archived [ZTF science images](https://irsa.ipac.caltech.edu/Missions/ztf.html) in fields near opposition. It assembles tracks across exposures, checks [JPL](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) and requests a [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) cone for fields with tracks. Each cross-match uses a reference epoch. Nearby-night pointings are queued for unmatched tracks. The original 8–150 arcsec/hour search runs alongside a separate 1–8 arcsec/hour shift-and-stack search. Short baselines restrict the usable range. This search does not target Planet Nine.

Across up to five days, candidate links use consistent catalogue IDs or rough position and angular-rate agreement. Short-arc fits include observer location, light travel time, two-body solar acceleration and three initial distance assumptions. Inspect the full solutions in the JSON. A fit can be degenerate or unbound. It does not prove linkage. For the known asteroid 85008 the explicit control adds [published MPC positions](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) to our own measurements. Those extra nights are external reference data.

## Verification and operation

On the 3090, run `~/.local/opt/forbit/verify a0dda577404b` or use the command in a report. Full records and promoted first-pass curves are retained. Rejected first passes retain a compact report, SHA-256, range, URL, source versions and peaks. Their replay downloads the same byte range and stops if it changed. Verification repeats the original full analysis where applicable, rechecks supporting data, compares CPU refits at the saved proposals exactly and checks all six peaks exactly on the fixed-point grid. Earlier reports retain their 0.005% tolerance on the strongest CUDA period because floating-point atomics can change rounding. Supplemental checks use current analysis code with a hash check on archived source snapshots. Historical software changes can require the saved version. The report JSON alone does not include raw files.

For [KIC 8149014](http://127.0.0.1:8147/#stars/8149014), the original review and the later visit are separate records. Reproduce the all-sector visit with `./verify 71f744380c9a` on the station. The first data set yielded 71 blended windows, with a depth of 131 ± 87 ppm. The target fit gave −1,455 ± 918 ppm from 31 windows. These measurements do not confirm the Kepler signal. The profile lists the most recent visit, which may change with new observations.

Two recovery checks are separate from the science counts. The unmasked [Kepler-167 e](http://127.0.0.1:8147/#stars/3239945) search paired events 1,071.2926 days apart. The [Kepler-11 g](http://127.0.0.1:8147/#stars/6541920) search withheld that planet and recovered 118.3799 days but failed the later S/N threshold of 5 with 4.103. Replay these particular reports with `./verify 5b56b1fec255` and `./verify 08195b963be5`. The command `OPENBLAS_NUM_THREADS=1 .venv/bin/python station/reference.py` creates and verifies new reference reports.

To package a full CPU report and its station supplements for a colleague, run the following on the 3090. The second command creates a separate review ZIP in the archive’s exports directory. It includes original pixels and cutouts when present. The portable review script hashes GPU records. Repeating the CUDA search itself requires the station. Nothing is sent automatically.

```bash
cd ~/.local/opt/forbit
OPENBLAS_NUM_THREADS=1 .venv/bin/python engine/forbit.py export a0dda577404b
.venv/bin/python station/package.py a0dda577404b
```

For a promising signal, obtain an independent reduction, check neighboring sources and aliases, and seek professional review with the raw inputs, window timings, comparison results and caveats. Review attribution, data rights and discovery-credit rules in the [project guide](../README.md) before contacting anyone.

The code lives under `~/.local/opt/forbit` and all station data under `~/.local/share/forbit`. Preserve the whole directory, especially the SQLite queue and compact records in `station/index.db`, the WAL, archived code, source catalogue, URLs and content-addressed inputs. Failed work is deferred with increasing delay. Completed records survive service restarts. The archive budget is 100 GiB including a 12 GB rolling cache. Keep at least 120 GiB free on the drive. The rolling cache stops at 140 GiB free. The [retention policy](#archive-rotation-and-replay) describes what can leave the disk and how to restore it. Fresh sky has separate pixel and alert retention as described above. These continuous searches consume substantial bandwidth and power. The historical source and survey lists are finite.

**Lossless TESS storage.** Run `python station/cutouts.py` for an inventory. Install the matching station readers first, then copy `station/forbit-cutouts.{service,timer}` to `~/.config/systemd/user/`, reload the user manager and enable `forbit-cutouts.timer` with `--now`. Every 30 minutes the timer considers 9×9 TESSCut ZIPs used by hash-verified watch reports. It skips files touched in the last hour. Before removing a raw copy it reads the installed zlib file back, checks the length and original SHA-256, and compares every byte. The watch, replay and export paths restore the exact ZIP on access.

**Repacking older TESS cutouts.** The station can also transpose the
complete rows of a stored ZIP by the FITS table stride before compression.
The remaining bytes stay in order. The writer uses this format only if it
beats plain zlib. Both formats decode to the identical original ZIP. Deploy
the current `cutouts.py` and restart `forbit-watch` and `forbit@vet` before
writing new files. Existing watch versions retain their archived sources.

Run `python -B station/repack.py --limit 500 --workers 2` for projected
savings. Add `--apply` to rewrite that batch. Each replacement is flushed,
decoded from disk and checked against the original SHA-256 and bytes
before atomic handoff. Continue with `--after DIGEST` using the last
reported `after` field. A restart from the beginning skips converted files.
Use `--legacy --only DIGEST --apply` to convert one master back to zlib
for older scripts that read `packed-tess` directly, including the frozen
`independent17` and `recent17` studies. To downgrade the whole station,
stop the cutout timer, run legacy batches without `--only` until none
remain and verify the inventory before changing readers. Allow room
for expansion. Negative savings represent added bytes.

**Retired lab visits.** This step is manual. With matching station
readers installed, run `python -B station/cutouts.py --lab` for an inventory.
Add `--apply` to compress only terminal TESS lab packets with one 9×9
TESSCut at seven decimal places. The result, URL pointer and single-link
raw file must have aged past the 24-hour lab cache lifetime. The selector
checks the packet, archived software, originating tile, lead and source
pointer. It excludes review cases, histories and queued work, then
rechecks the recorded disposition, queue, packet and pointer before
removing the verified redundant raw copy. No lab report or URL record
is rewritten.

Current field studies can read the compressed bytes directly. For an
older study or a library that expects an ordinary raw path, restore
the packet first with `python -B station/cutouts.py --restore-lab DIGEST`
using the full lab packet hash. This checks the saved source files,
prints the version directory and verifies the restored TESS ZIPs.
Leave room for the raw copies. The pinned archive engine and the
lab's network cache do not themselves unpack cold files. Replaying
the published inputs offline avoids refreshing an expired URL.

Back up **both** `packed-tess/` and `raw/`. Each can hold the only copy of an observation. Older station readers require the raw ZIPs. Stop the timer before downgrading and first restore any packed inputs you need with the current reader. Check `journalctl --user -u forbit-cutouts.service` for held objects, missing files and invalid reports. Unique evidence still accumulates and the same storage limits apply.

**Replaying an older watch report.** The current extraction can differ from the version used to create the report. For example, the way missing aperture pixels contribute to background subtraction changed in December 2026. Keep the original report. From the installation directory, set `digest` to its full 64-character watch digest. The first command verifies the report, source files and restored inputs and prints the archived source directory. It never runs archived code.

```bash
version=$(.venv/bin/python -B station/cutouts.py --restore-watch "$digest") && echo "$version"
# After reviewing and trusting that archived code, with the recorded dependencies
if [ -n "$version" ]; then
  PYTHONPATH="$version:station:engine" .venv/bin/python -B -c 'import monitor, sys; monitor.verify(sys.argv[1])' "$digest"
fi
```

Use only your own trusted station archives. Source checks bind the recorded files to the report. Older reports may rely on helpers from the installation. A replay succeeds only if the recomputed result matches the recorded one.

```bash
systemctl --user status forbit-{watch,buffer,screen,survey,calibrate,stack,evidence,tica,tiles,alerts,lab,investigate,brighten,coincidence} forbit@{confirm,gpu,ztf,orbits,vet} forbit-web
journalctl --user -u forbit-buffer -u forbit-screen -n 25
# To pause GPU work and later resume it
systemctl --user stop forbit-screen forbit@gpu forbit-calibrate forbit-stack forbit-tiles
systemctl --user start forbit-screen forbit@gpu forbit-calibrate forbit-stack forbit-tiles
```

From the local checkout, `./station/deploy` rebuilds the web app and updates the existing station. It expects the pinned engine, Python 3.13.15 environment, RTX 3090 driver, NVRTC 12.9.86, FrankenNumPy extension and source table already on that machine. It does not reinstall the OS, edit firewall policy or configure hosted CI.

## Component selection on 12 December 2026

The [inventory](repositories.csv) covers 233 public [Dicklesworthstone repositories](https://github.com/Dicklesworthstone?tab=repositories) by metadata with a closer README pass on 21. Only relevant numerical paths were timed. This was not a line-by-line audit of every project.

| Component | Decision |
| --- | --- |
| [FrankenNumPy](https://github.com/Dicklesworthstone/franken_numpy/tree/4cfec83fc9d16876b1cdd1fe4b087472d92de120) | Built the CPython 3.13 release wheel with maturin. The CUDA pipeline uses its Python namespace for cleaning. It can fall back to installed NumPy. Keep the upstream license and rider with the private installation. |
| [FrankenTUI](https://github.com/Dicklesworthstone/frankentui) and [FrankenSQLite](https://github.com/Dicklesworthstone/frankensqlite) | Keep the native laptop workbench and its marks. Standard SQLite WAL coordinates the separate Python station workers. |
| [FrankenSciPy](https://github.com/Dicklesworthstone/frankenscipy), [FrankenJAX](https://github.com/Dicklesworthstone/frankenjax) and [FrankenTorch](https://github.com/Dicklesworthstone/frankentorch) | No demonstrated replacement for this combination of FITS, WCS, [Astropy BLS](https://docs.astropy.org/en/stable/api/astropy.timeseries.BoxLeastSquares.html) and CUDA period folding. Keep the measured GPU kernel and separate CPU reference path. |
| [FrankenThreeD](https://github.com/Dicklesworthstone/franken_threed) | Its status at review reported no measured speedup. The site uses Three.js directly. |
| Other reviewed projects | Dataframes, graph libraries, simulators, media processing, search and audio Doppler analysis did not address the measured bottlenecks. |

On KIC 5689121 the median of 13 warm runs measured 34.34 ms for NumPy preprocessing and 30.56 ms for the FrankenNumPy namespace. Median absolute deviation alone went from 1.10 to 0.33 ms. All 34 observed arrays tested matched element-for-element, treating corresponding NaNs as equal. The original CPU search took 18.57 s. The 400,000-period CUDA proposal stage took 0.58 s for this star, excluding CPU refits and transfers. These are different searches. Over the first observed windows, the CPU-first worker delivered 22 results in about 16 minutes and the GPU-first worker delivered 47 in about 4½ minutes after the masked pass was enabled. These small live windows include variable network speeds and are not guaranteed rates.

**Kepler storage.** The cutout timer also compresses retained stitched inputs
older than an hour. Keep the entire shortlist directory including `.k1` files.
The reader reverses a byte shuffle and checks the original digest. Run
`python station/stitched.py` for counts or add `--apply` after upgrading the
readers. Hardlinked studies, outstanding confirmations, active science
promotions and resampling inputs stay ordinary FITS. A compressed copy is
read back, verified against the screen and compared byte for byte before
the original path is retired. Older installations require unpacking first.

## Archive rotation and replay

Admission uses the larger of apparent and allocated bytes under the data
root, including the rolling caches. The shared measurement in
`.archive-usage` is reused for up to 20 seconds. Bulk intake yields at
94 GiB, follow-up at 96 GiB, below the 100 GiB ceiling. This is cooperative
admission. Filesystem quotas are separate. If irreplaceable evidence fills
the budget, new downloads can pause again. Check the measurement, disk
reserve, timer logs and active queues before resuming.

The cutout timer runs about every 30 minutes. It first compresses older
cutouts and stitched curves. At 88 GiB the [retention worker](retention.py)
aims for 81 GiB. It retires reproducible inputs older than an hour, including
completed control exposures, selected KBonus curves, ZTF images and quiet
TESS visits. It checks the original bytes, writes a receipt under `replay/`
and rechecks the file under lock. Keep those receipts in backups. A receipt
includes the original hash, URL and size. TESScut receipts also store the
edges of the ZIP because the service regenerates header metadata.

This policy keeps reports, active reviews, hard-linked studies, pending
controls, dip sectors and the sealed experiment fields. A retired product
may require an online replay. Service outages, changed data and a full
archive can prevent recovery. A missing file without a receipt or a
different digest fails the check. Run these commands from the deployed
checkout, with the station environment active.

```sh
python -B station/retention.py                    # preview
python -B station/retention.py --restore "$sha256"
systemctl --user list-timers forbit-cutouts.timer
journalctl --user -u forbit-cutouts.service -n 15
```

For older oversized rolling databases, stop the affected readers and
writers before migrating. Allow scratch space for a second copy of the
smaller window on the same disk. Preview with `python -B station/resize.py`
and add `--apply` to commit the smaller windows. The migration preserves
pending blind inputs, high water marks and the K2 manifest. A digest,
integrity, schema or lock failure blocks replacement.

## Desktop health alerts

Run `python -B station/health.py` on the station for a single check.
On the observing desktop with an existing trusted SSH alias `3090`,
a user session and `notify-send`, install the independent monitor.

```sh
install -d -m700 ~/.local/lib/forbit
install -m600 station/health.py ~/.local/lib/forbit/
install -m644 station/desktop/forbit-health.* ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable --now forbit-health.timer
systemctl --user start forbit-health.service
journalctl --user -u forbit-health.service -n 6
```

The desktop checks every five minutes. It reports a storage stop,
failed workers, stale survey heartbeats, two consecutive missed probes
or 30 minutes with work in the Kepler queue and no progress. It reports
changes including recovery and queue exhaustion. A sleeping desktop
can only check again after waking. Health alerts have no scientific
promotion or specialist contact privileges.

See the [moving-object checks](../research/sky22/) for the additional
observatory-specific Horizons comparisons on the private fresh feed.
