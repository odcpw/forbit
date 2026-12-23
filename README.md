# fOrbit

A star dims every two days. Does a planet orbit it every two days, or do two stars eclipse each other over four? [Download the interactive example](https://github.com/odcpw/forbit/archive/refs/heads/site.zip), unzip it and open `index.html`. It works offline. [View the page source](docs/).

[![Interactive illustration of a pair of eclipsing stars with alternating deep and shallow dips](docs/preview.jpg)](https://github.com/odcpw/forbit/archive/refs/heads/site.zip)

**A local astronomical observatory for searching public archives.** The [CPU benchmark](station/benchmark/README.md) is the quickest way to evaluate the transit search without a GPU or access to a running station. The [research notes](research/README.md) describe earlier GPU comparisons. Study enrollment, observing records and specialist decisions stay with the operator.

The MIT license in `station/benchmark` applies to that benchmark. The wider repository has no blanket license. Archive terms and third-party notices continue to apply.

## Research decisions

[**Which star produced the signal?**](research/compare25/) We compared fOrbit with TESS_Localize on 192 held-out fields. Each correctly assigned just one of the 96 weakest planted signals. The comparison failed its error and reliability checks. Neither rule entered the live search.

[**Which TESS visit should we use?**](research/coverage24/) We locked the exact samples before opening the brightness data. Choosing by coverage made 20 of 36 planet hosts measurable, up from 12. Requiring repeated dips reduced triggers on unrelated stars, yet eight binary fields still passed on both stars. We kept the methods experimental.

[**Could we predict a transit on a later visit?**](research/reserve23/) We fixed 24 known systems before acquiring photometry and locked the forecasts before opening the return visits. Fourteen passed, eight lacked comparable coverage, one had no forecast and one missed. We also [checked for shared signals in Kepler](research/related23/), [measured mistaken asteroid matches](research/link23/) and [worked out how much independent evidence a follow-up would need](research/calibration23/). These are research results. The discovery criteria remain unchanged.

[**Can we predict a distant object’s next position?**](research/dec23/) Using earlier observations of known objects, a gravity model placed 44 of 46 within 30 arcseconds after a median gap of 250 days. A straight-line model with parallax placed 36. Both received the correct links between observations. Two separate blind image experiments fell short of their targets.

[**Where fOrbit gains and loses detections**](research/synthesis/) Across 1,920 Kepler stars the expanded period search recovered 834 simulated faint signals versus 449. At a fixed 1,400 reviews, changing both the search and ranking gained 20 correct slots. The review covers the other searches, missed signals and what to test next.

[**Can a second dip be distinguished from an unequal eclipse?**](research/roadmap/geometry/) A blind shape test found 263 of 384 planted displaced dips versus 21 before. It passed eight research checks. Whether it can distinguish independent sources on real stars remains open.

[**When two eclipses drift past each other**](research/roadmap/detuning/) A new check flagged 111 simulated lookalikes. The previous method had caught all 111, and the new check lost two genuine injections. We kept it out of the live survey.

[**Can we trust an extra dip?**](research/roadmap/uncertainty/) All 26 research checks passed on fresh Kepler backgrounds. The joint fit cleared 27 of 29 remaining simulated lookalikes. Two new checks each cost a correct faint signal. The live survey stays unchanged.

[**What else could explain a deeper eclipse?**](research/roadmap/rivals/) On 384 new Kepler backgrounds, three checks preserved all 404 correct simulated recoveries and reduced ordinary control failures from five stars to three. The limit was two. The live search stays unchanged.

[**Can we recover a period missing from the six best peaks?**](research/roadmap/lattice/) On 384 fresh Kepler stars, the expanded search recovered 160 simulated faint signals versus 89. At 280 reviews it retained 48 versus 31. Both methods flagged the same five control stars against a limit of two. The experiment failed and the live search stays unchanged.

[**Which of six periods deserves follow-up?**](research/roadmap/competing/) On 384 new Kepler stars, comparing rival periods recovered 81 simulated faint signals versus 50 with the strongest peak. When we matched the number of reviews, both lists retained 29. The live search is unchanged.

[**Can a weak dip hide inside a stronger one?**](research/roadmap/joint17/) We enrolled 384 Kepler stars to test simulated dips. Given the long period and timing, the new fit distinguished 263 pairs. Starting from the observations alone, the search recovered 46 individual weak signals. The difference tells us where to look next. [Follow-up with other telescopes](research/roadmap/independent17/) left three real alerts unresolved.

[**Which orbit would you trust?**](research/roadmap/blind/README.md) We hid 260 spectroscopic periods and searched TESS observations. At the same review budget the new ranking made one more mistake against the primary references. It also lost on both injection tests. Three perfectly symmetric simulations gave strong support to the wrong orbit even after our extra check. The live search stays unchanged.

[**Track the 18 original experiments**](research/roadmap/README.md) for the evidence and stopping conditions. [Eight alternating patterns](research/roadmap/orbits/repeat/README.md) repeated on two later TESS visits, but only one matched a doubled catalogue period. [Paired stellar velocities](research/roadmap/orbits/velocity/README.md) exposed competing periods. [A Kepler control audit](research/roadmap/audit/extended/README.md) shows how long-period detections can pass screening with too few events for vetting. These findings leave live search and manual review rules unchanged.

## Reproduce the latest experiments

[**Does the signal belong to the star?**](research/round-eleven/README.md) follows ten TESS signals into later observations, tests real transit timing and compares moving-object forecasts across five new Pan-STARRS fields. Five-minute timing matches improved from 21 to 39 on 179 stars. [The most persistent dip](research/round-eleven/sources/README.md) also showed a second dimming in eight later visits. All ten remain below specialist review.

[**Which signals keep coming back?**](research/round-ten/README.md) reports a fresh blind test on 1,050 southern TESS stars. The activity check cut reviews from 49 to 25, above the limit of 12. A separate timing fit put both planted events within five minutes of their predicted times on 653 stars, up from 220. [Seventeen control signals repeated in later observations](research/round-ten/trial/Later.md). Verify the blind test offline with `python -BI research/round-ten/trial/record10.py`.

[**Can two periods predict a later sector?**](research/round-nine/README.md) reports a blind test on 1,050 TESS stars, a stellar activity model, repeat observations and a three-night moving-object study. The combined search gained 31 clean recoveries but failed both requirements. Verify the decisions offline with `python -BI research/round-nine/trial/results.py`.

[**Does the second signal need a second orbit?**](research/round-eight/README.md) compares a [joint model](research/round-eight/joint/Math.md) with a sequential search, tests predicted absences and three-night tracks, and repeats the fixed-period experiment on TESS. The TESS measurement passed. The new K2 search still produced too many control alerts. Verify the two trials with `python -BI research/round-eight/joint/record.py` and `python -BI research/round-eight/transfer/experiment.py verify`.

[**Can the search find both periods on its own?**](research/round-seven/README.md) reports the blind K2 trial, joint source modeling, curved moving-object searches and an independent CoRoT replication kit. Clean recoveries rose by 36, but the new fit exceeded the review limit. Verify all 4,200 decisions offline with `python -BI research/round-seven/transit/outcome.py`.

[**Does the gain survive a different set of stars?**](research/round-six/README.md) reports a blind test on 1,050 CoRoT backgrounds, cross-instrument timing checks and wider moving-object images. The guarded fit recovered 124 more planted pairs with orbital clocks supplied. Verify the published votes offline with `python -BI research/round-six/transit/validate.py`.

[**What observations can we hold out?**](research/round-five/README.md) reports coverage for new CoRoT stars, TESS event images, stellar velocities and two-night Pan-STARRS fields. The collection and offline checks are public. Host lists and observations stay private. No new detector was scored.

[**Which signals survive independent checks?**](research/round-four/README.md) compares guarded transit measurements, physical source attribution and two-night orbit searches. It includes a mandatory sample-size and statistical power check for the new blind challenge. Run `python -BI research/round-four/verify.py` with the documented scientific Python environment.

[**When should a second signal count?**](research/round-three/README.md) explores transit contamination, missed binaries and faint moving objects. It includes a blind CoRoT challenge, a fixed-budget motion comparison, two Lean proofs, compact decision records and the failures that prevented adoption.

From the repository root, check the published records offline with Python 3.10 or newer.

```sh
python3 -I research/round-three/verify.py
```

## The observatory

Search archived light curves for repeating dips, or search a night of sky images for moving sources. Use the Omarchy **fOrbit** launcher or run `forbit`. Start with **h** for asteroids or **n** for stars. The terminal works on demand against its own local archive. The optional [station](station/README.md) runs continuously against a separate archive. See the [station notes](station/README.md) for the GPU search, verification and operating limits. Nothing uploads results, registers a team, proposes names or submits observations.

## What to look at first

Press **/** and enter `5689121` to see a previously reported signal. The dots compare the first part of the data with later measurements at the predicted times. One unit on the horizontal axis represents the fitted transit duration. **2** shows the individual opportunities. **3** shows the source, data quality and replay information. **Esc** clears a filter. Try `85008` for an asteroid and use **← →** to switch tracks. The stamps follow each source and rescale brightness separately. Compare the coordinates to judge movement.

| Key | Action |
|---|---|
| **h** | Choose the next suitable night from a 60-day ZTF search near RA 170.34°, Dec +5.07°, starting 2021-01-26. |
| **f** | Search a specific ZTF field. Enter a UTC date and two decimal degrees, e.g. `2021-03-05 170.39 5.08`. |
| **n** or **s** | Take the next five unseen KIC numbers from the M-star list or enter one KIC number. Unseen means absent from this local archive. |
| **↑ ↓** or **k j** | Choose a record. The list moves out of view on narrow terminals. |
| **1 2 3**, **PgUp PgDn**, **g G** | Choose a view, scroll it, or jump to its first or last page. |
| **m** | Cycle through follow-up, reviewed and unmarked. Filter on `follow up` to revisit marked runs. |
| **v** or **e** | Verify offline or verify and export a ZIP. The export includes raw inputs, analysis source, pinned dependencies and the full report. |
| **b** or **c** | Run reference searches or modified-data controls. |
| **Ctrl+K**, **?**, **Ctrl+T** | Search actions, read the keys, or switch palette. |
| **r**, **x**, **q** | Reload results, stop a job, or quit. Completed reports survive interruption. |

## The first search

On 12 December 2026 in Zurich, the local run recovered both Kepler signals described in [OpenAI's account of the Codex and Astra searches](https://openai.com/index/searching-for-distant-planets-with-astra/). These stars were chosen because of that report. The period search received no expected period. A positive window means its mean in-transit flux was lower than its local baseline. Individual windows need not be significant.

| Record | Early fit | Later positive windows | Interpretation |
|---|---:|---:|---|
| KIC 11446443 | 2.470613 d | 96 / 96 | Known planet [TrES-2 b](https://exoplanetarchive.ipac.caltech.edu/overview/KIC%2011446443). NASA KOI K00001.01 and DR25 match. |
| KIC 5689121 | 13.769534 d | 23 / 23 | Previously reported. Later mean depth 1,795 ± 145 ppm. |
| KIC 6691030 | 4.771990 d | 80 / 88 | Previously reported. Later mean depth 2,789 ± 276 ppm. |
| KIC 9970756 | 0.787188 d | 114 / 152 | A sine wave fits better in both windows. The trough lasts 28% of a cycle. Set aside. |

Of 30 additional stars, 20 lacked enough usable samples and 10 failed screening. The initial search passed KIC 9970756 before the sine and duration checks were added. The original engine and reports remain in `pilot-v1/`. The current 30-star sample informed those checks, so it cannot be used to estimate the false-positive rate. The injected 3.617-day box in KIC 6099813 was recovered at 3.616992 days. An inverted copy failed the screen. Two controls cannot measure survey completeness.

Four real [Zwicky Transient Facility images](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) on 2021-03-05 yielded five tracks. All matched [JPL's two-pass Small-Body Identification service](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) for Palomar station I41. The measured offsets at the comparison epoch ranged from 0.262 to 0.671 arcsec. Four frames on 2021-02-24 produced no qualifying tracks. Short gaps, filters, image edges, weather, limiting magnitude, speed and crowding affect recovery. Neither result says the field is exhausted.

## Running larger searches

```sh
forbit list
forbit next 25
forbit scan 5689121 6691030
forbit hunt --start 2021-01-26 --ra 170.34 --dec 5.07 --size 0.36
forbit field 2021-03-05 170.39 5.08 --size 0.44
forbit show 0a0b72d624c9
forbit verify 0a0b72d624c9
forbit export 0a0b72d624c9
```

The last three examples use a run ID from the installed archive. Supply the ID printed by your own run on another machine. Start with small batches. A light curve can exceed 10 MB and a field downloads up to eight cutouts plus metadata. The cache is retained. New requests pause below 2 GiB free space. Avoid simultaneous batches on the same list. A failed batch prints failed IDs and retains completed results. Repeating `next` skips completed observed KICs, including insufficient coverage. Use `scan` to repeat a target. **h** stops when the example field has no more suitable nights. Use `hunt` with another start date or field to continue. Prefer moderately crowded ecliptic fields around opposition with good cadence.

Every search uses the first cached snapshot of each URL until you pass `--refresh`. Refresh relevant catalogs and inspect the latest literature before claiming novelty. Archived reports keep references to the original bytes. A timeout or inaccessible catalog is an incomplete search. Repeating the command can reuse completed downloads.

## Standards for a lead

**Stars.** [Martínez-Palomera and collaborators' KBONUS-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg) includes background sources extracted from Kepler target pixels. This version searches KIC-tagged light curves only. It filters quality and flattening flags and extreme errors, normalizes by quarter and runs [Astropy BoxLeastSquares](https://docs.astropy.org/en/stable/api/astropy.timeseries.BoxLeastSquares.html) over 80,000 periods between 0.7 and 25 days in quarters 0–11. It refines the strongest peak, freezes period, epoch and duration, and measures later quarters separately with local sidebands. BKJD means BJD on the TDB scale minus 2,454,833 days. Ppm are parts per million of baseline flux.

The estimated errors use the larger of event scatter and a propagated cadence noise floor. Correlated noise and trying many periods preclude interpreting S/N as discovery probability. Positive sine-minus-box log likelihood favors a smooth variation. The review rules also consider depth stability, alternating eclipses, a secondary dip or brightening, duty cycle, event counts and sign consistency. The final ranking uses the later data, which are therefore no longer untouched validation data. The same pipeline produced both parts of the photometry. Multiple systems, longer periods, very deep eclipses and Gaia-only sources can be missed.

[The NASA KOI and DR25 tables](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_KOI_docs.html) are checked at the target and within 60 arcsec for common period ratios. A match is a warning. An empty match list leaves the literature, other catalogs and most contamination checks open. For a survivor, inspect per-quarter shapes, compare alternate aperture extraction, mask known events, check the [Kepler binary catalog](https://keplerebs.villanova.edu/) and nearby Gaia stars, and locate the dimming in difference images from the original target pixel file. Check whether the claimed star actually faded. Seek an independent reduction, a second instrument if feasible and professional analysis before proposing planetary status. [NASA's vetting overview](https://exoplanetarchive.ipac.caltech.edu/docs/PurposeOfKOITable.html) explains the common failure modes.

**Moving sources.** The image search finds peaks above a robust background threshold, measures centroids, applies the FITS sky-coordinate solution, filters stationary sources and fits straight tracks at 8–150 arcsec/hour. It requires at least three separated detections over at least half an hour. JPL matching uses a single reference epoch with 5 arcsec position and 6 arcsec/hour rate tolerances. Blends, uncertain ephemerides, duplicate tracks and spurious alignments remain possible. This search is poorly suited to distant slow bodies or very fast nearby objects.

For an unmatched track, blink the original field at fixed sky coordinates. Check image artifacts, exposure midpoints, star residuals against Gaia and repeat the measurements independently. Requery JPL and [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) at each epoch. Check earlier reports and obtain another night before attempting an orbit. Establish data rights, credit and observer details with the survey or a collaborating observatory. Follow [Minor Planet Center guidance](https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/reporting-observations/) on astrometry and ADES. Use the ZIP for independent review and prepare any subsequent MPC submission separately.

## Naming

For a family dedication, pursue an ordinary main-belt asteroid through a program that establishes individual credit. The [IAU working group's rules](https://www.wgsbn-iau.org/documentation/NamesAndCitations.pdf) allow a named discoverer to propose a child's name. The ten-year proposal window starts at numbering. The discoverer's own surname is excluded, names are limited to 16 characters, and the committee decides. Some classes have special themes. A survey may receive the credit. A public-archive detection carries no automatic personal entitlement. Keep children's details private until there is a real proposal and you understand what would be published.

The [International Astronomical Search Collaboration](https://iasc.cosmosearch.org/Home/Registration/1000) offers a structured route with Pan-STARRS images. It calls for a team of at least two, access to Windows, Astrometrica and reporting via the campaign. Confirm individual credit and naming arrangements before enrolling. Its data and workflow are separate from fOrbit. Exoplanets ordinarily receive host-based designations. The [2019 NameExoWorlds campaign](https://nameexoworlds.iau.org/2019naming-rules) excluded living people.

## Replay a multiwavelength field

The private station samples bright and dark [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) redshift tables and positions from the infrared, companion and fading searches. Three fixed reference fields check coverage first. For each field, fOrbit queries [Pan-STARRS](https://archive.stsci.edu/panstarrs/), [VizieR](https://vizier.cds.unistra.fr/) (Gaia DR3, GALEX AIS, ATLAS variables and VLASS epoch 1 components), [LoTSS DR3](https://www.lofar-surveys.org/dr3.html) and [HEASARC](https://heasarc.gsfc.nasa.gov/W3Browse/) (Chandra, eROSITA, XMM-Newton and NVSS). It samples [SPHEREx](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) DR1 or QR3 cutouts at individual positions. The quoted wavelength comes from the image at that pixel. The surface brightness relative to nearby sky is exploratory. It cannot establish a spectral feature.

Open **About this observatory → Multiwavelength fields → Browse surveys and download evidence**. Download and unpack a field ZIP. Check `sha256sum -c SHA256SUMS` and run `python replay_field.py` with the CPU dependencies in `requirements.txt`. Replay reads saved responses offline, recomputes the selected rows, associations and shifted controls, and compares them with `field.json`. Each pair's zero-based `a` and `b` index the rows of its left and right products. The seed position is an input. Replay cannot supply missing coverage or prove an identification.

The station reserves 500 MB of its 12 GB cache for these fields and limits response data to 1.6 GB per rolling day. Older files rotate out. A closed field may include empty or capped tables and may lack data from unreachable services. Coordinates come from different epochs. Multiple rows, source motion, crowding and patchy coverage complicate matching. Shifted counts use positions with room for all four offsets in the requested cone and do not estimate a discovery probability. These measurements cannot promote a lead or trigger outreach.

### Inspect an object and replay its score

Open **About this observatory → Multiwavelength fields → Object search and anomaly scores** on the private station. Choose a flagged object or enter an exact catalogue ID. Each visit preserves the evidence separately. Repeated catalogue entries are not independent observations. Field times indicate processing time. An object record can link several catalogues only when all member pairs have direct, unambiguous positional matches in uncapped tables. Epoch differences, proper motion, beam sizes and blends remain possible explanations. The interface keeps nearby conflicting matches separate.

**Replay score** downloads an object's measurements, its exact peer sample and source code while they remain cached. Check `sha256sum -c SHA256SUMS`, install the included CPU requirements in an isolated environment and run `python replay_object.py`. This verifies contrasts and flags from the saved object records. Use **Raw field** separately to verify catalogue extraction and positional associations. Raw files and peer samples rotate independently. Lookup covers retained records in open fields. The dashboard shows up to three examples per leading channel.

### Motion, coverage and observing histories

The [DESI public mirrors](https://data.desi.lbl.gov/doc/access/) supply redrock files. The collector uses S3 directory listings and can switch to the European mirror on a transient transfer failure. It preserves FITS checksums and programme, pixel and identity checks. DESI contributes optical fluxes and errors across the sampled field. A [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) cone extends 0.02° beyond the most distant usable DESI row, down to G = 18.5, capped at 20,000 rows. Deeper [Pan-STARRS](https://catalogs.mast.stsci.edu/docs/panstarrs.html) coverage remains local to the central 0.04°. Empty, unavailable and truncated catalogues cannot establish isolation.

The [positional association model](https://arxiv.org/abs/0707.1611) uses available motion, reference epochs, astrometric uncertainty, survey floors and local source counts within 60″. It compares a Gaussian location likelihood with a Poisson background, uses equal prior odds for presence and absence, and normalizes against competing matches in each direction. Adopt the smaller conditional probability. Open groups require at least 0.99, no competing neighbour inside the gate and a direct edge for every pair. Survey epoch approximations, resolution and spatial incompleteness limit these model estimates. No empirical identification accuracy is claimed. Older raw kits retain their original reader. Unscored legacy links stay excluded.

The latest 96 open field records support score replay. A separate ledger keeps up to 150,000 dated object visits under the same storage guard. Exact catalogue aliases find measurements even after a peer bank rotates. DESI dates refer to spectroscopy. Targeted [NEOWISE](https://irsa.ipac.caltech.edu/Missions/wise.html) W1 and W2 measurements use real exposure dates. Keep upper limits separate, combine at least four high-quality detections per 30-day bin and compare a stationary exponential Gaussian process with a fitted step after six bins spanning a year. The change date is selected from the data. Treat it as descriptive. A fixed aperture can lose a moving source and a neighbour can contaminate it.

Infrared positions request six [SPHEREx](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf) channels as availability and the transfer budget allow. Other positions retain single-band sampling. The reader subtracts zodiacal emission and a clipped, inverse-variance local sky and propagates shared sky uncertainty. The spectral reconstruction deduplicates exposures, combines nearby wavelengths by inverse variance and fits a power law from four points with wavelength leverage. Five points also permit exploratory stellar and warm-dust blackbody templates. The measurements are aperture fluxes at actual pixel wavelengths. They can span different dates and lack aperture corrections, instrument covariance and a blend model. No spectral classification follows from a fit.

### Locked DESI comparison

Version 1 remains an archived pilot. Version 2 reserves 600 MB within the 12 GB rolling cache. Read the [locked protocol, limitations and reproduction instructions](station/COLOURS.md). The private dashboard offers **Download the CPU methods and synthetic benchmark** under **Blind colour study**. This code-only ZIP contains no sky data or station configuration. The separate real-data replay becomes available after closure. A passing comparison can only qualify the five-band method for manual review. Exploratory scores across other channels have no calibrated significance. No candidate can be promoted or sent to a specialist from this pipeline.

## Replay the balanced blind trials

Open **Research checks** in the observatory lab. Once both studies close, the offline replay section offers a JSON download and a command with the two result digests. Keep those digests separately. The command runs locally in this checkout with Python, NumPy, SciPy and Astropy at the versions recorded in the download. It checks the source, host assignments and result hashes, then recomputes the paired statistics. It does not rerun image extraction or the GPU search.

The original red and outside-DR25 queues were exhausted. The new sample pairs the deep and long survey groups with two fainter groups outside DR25 (17 < G ≤ 19), split by red-star catalogue membership. All four require at least 12 quarters, a PSF fraction of 0.40 and crowding of 0.75 or better. A 36-arcsecond exclusion around earlier targets and between study targets reduces overlap. The samples test transfer to these populations. They cannot establish survey-wide discovery rates.

* **Noise forecasts** use 48 new stars per group. Four pilot draws predict exceedances in twelve further draws at the historical 99th percentile. Whole stars are resampled within groups. A better mean score alone cannot pass the individual coverage and calibration checks.
* **Brightenings** use another 16 stars per group. Both methods see the same untouched curves, added sinusoidal variation, isolated flares and injected pulse trains. The trial counts a recovery only at the correct period and phase. It requires a one-sided paired exact p below 0.025, full coverage, no loss in any group and no new stars flagged in any control condition. Control flags measure review workload. Real signals may be present in the original photometry.

Neither study changes production rankings or sends reports.

### Secondary discovery channels

Open **About this observatory → Secondary discovery channels** on the private dashboard. Filter by KIC, Gaia ID or method and select **Inspect** to compare early and later observations. The JSON download includes input hashes, the survey record ID, measurement details and method versions. Agreement on the same data is correlated. The catalogue checks cover only linked periods and common harmonics.

`forbit-secondary` collects earlier alternate-period flags and compares the box and expanded brightening searches on observed Kepler curves in the rolling cache. For rejected transits it tries the wider timing correction only when the original fit could change, requiring the narrow veto to reproduce. It skips the three reserved Kepler partitions, sealed targets and identified study aliases. It neither downloads nor pins data. Older flags may outlive their cached curves.

The worker checkpoints separately within 150 MB of the 12 GB cache. Its inputs are read-only. A flag creates no survey, alert or outreach entry. Keep these observations out of future blind tests. Any production change needs fresh blind validation against predeclared criteria and manual approval.

## Reproducibility and installation

The Rust interface uses [Doodlestein's FrankenSuite](https://github.com/Dicklesworthstone/Dicklesworthstone#the-frankensuite), specifically FrankenTUI 0.7 and FrankenSQLite 0.4.10 for review marks. The adjacent `f-suite-ui` crate supplies shared desktop controls. Astropy, NumPy and SciPy perform the measurements locally. No model or API key is needed. The project requires Rust nightly, uv and the sibling UI crate. Run `./install.sh` after moving or changing the checkout. The installed binary locates the worker and virtual environment in this directory.

Data live under `~/.local/share/forbit` by default. Set `FORBIT_HOME` for an isolated archive. The reports in `runs/` include source URLs, access times, settings, hashes, dependency versions and event measurements. Input files in `raw/` are named by SHA-256. The review database is separate from the immutable scientific record. The screen reads saved values. Verification explicitly checks the report and input hashes, recomputes without network access and compares the full result. Hashes cannot establish authorship, priority or the nature of a source. For changed code, use the matching ZIP or the saved source in `engines/` with the recorded Python environment. Review the code before executing a shared bundle.

Data credits include [KBONUS-BKG, DOI 10.17909/7jbr-w430](https://doi.org/10.17909/7jbr-w430) under CC BY 4.0, NASA's Exoplanet Archive, ZTF/IPAC/IRSA and NASA/JPL. Check each provider's publication acknowledgments before sharing results.
