# A prospective choice of archival TESS visits

## Question and stopping rule

For a fixed published clock, does choosing a sector by usable sampling recover more real dips than using the latest listed sector? Does demanding repeat wins within a sector reduce triggers on empty clocks without losing planets? Report paired gains and losses on the enrolled denominators and separately on jointly measurable stars. Unit of comparison is one star, or one binary field when looking for transferred signals. Stars, related apertures, observing sectors and arms may share noise. No pooling for a survey probability, no ranking change, no automatic acceptance, no re-tuning after the reveal. This is a known-clock diagnostic. A binary recovery is an expected eclipse, not evidence for a planet.

Freeze the roster, software and rules before requesting products. Commit and push the coverage receipt before opening the first brightness column. The operator controls the files and commits. This is a holdout of flux, not blinded catalogue identity or third-party custody. Later replays check reproducibility and do not add trials.

## Enrollment by metadata

Use the [PS table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) from NASA's Exoplanet Archive. Request the following via TAP in CSV.

```sql
select pl_name,tic_id,pl_orbper,pl_trandur,pl_tranmid,pl_tsystemref,pl_pubdate,ra,dec,pl_refname from ps where tran_flag=1 and pl_tranmid is not null and pl_trandur is not null and pl_orbper < 11 and pl_pubdate < '2018-01'
```

Require a pre-2018 ADS reference and transit epoch. Keep the last eligible row in publication, reference, planet name and epoch order per TIC. Keep a single clock even on multi-planet hosts. Treat BJD as TDB when unspecified and subtract 2457000. Precision, unknown time standards and period drift can all limit recovery. Do not refit. For binaries use the archived [MAST TESS-EBs](https://stdatu.stsci.edu/hlsp/tess-ebs) table, one signal per TIC, excluding known planet hosts. Use catalogue phase zero bjd0 (which need not be the deeper eclipse or the precise Gaussian centre) and the primary two-Gaussian width in orbital phase times the period as a duration proxy. Require catalogue sectors ending by 39, updates by the end of 2021 and test sectors 47–96. For planets use sectors 1–96. Both use periods below 11 days, durations between 0.5 and 7 hours and periods at least 5.2 durations long.

Use the [enrollment script](enroll.py), original 96 two-minute target lists, sector download manifests and the frozen metadata checksums. Exclude earlier station and workspace TICs, both earlier timing rosters including failures, stars within six arcminutes of prior exposure positions and within 24 arcminutes of prior field centres. This best-effort inventory cannot rule out all pixel exposure. Keep six arcminutes between selected systems. Sort by SHA-256 of coverage24/TICNUMBER.

1. Take 24 binaries with an eligible neighbour 10–120 arcseconds away on the same detector, closest then most recent. Use the binary clock on both. Proximity is a contamination risk. Neither an individual match nor its absence proves the source.
2. Take 36 planet hosts and 24 other binaries with two or more listed sectors. Take the latest three or all if fewer, except take the latest ten when at least ten are available.
3. For each repeated target, copy the same clock to one distant target on the same camera and CCD in each selected sector, at least half a degree away. Choose the closest latest-sector target-list magnitude, breaking ties by TIC. Do not relax these rules for unmatched hosts. Exclude known PS, TOI, CTOI and binary IDs from comparison and neighbour targets. A real comparison star is not assured constant. Its clock is unrelated by construction.
4. Also generate one signal-free comparison per repeated source using its exact timing support. Use a deterministic PCG64 seed derived from the source TIC and sector. Add unit Gaussian white noise to a stationary unit-variance Gaussian AR(1) process with a ten-row decay time. The amplitude is 0.001 for each component around unity. These constructed negatives test noise with a known absence of transits, not full survey realism.

## Coverage lock

Use the enumerated SPOC two-minute light curves only. Hash the complete files as opaque bytes. Check the HDU checksums, identities and time system. Read only TIME and QUALITY columns, without examining brightness, error, background, centroid or pixel data. Use finite, increasing timestamps at zero quality flag, at least 6,000 such samples spanning at least 15 days. Quality flags are pipeline products and can depend on the observations.

Use the [previous geometric rule](../reserve23/Protocol.md) with K = min(8, floor(period / (2.6 × duration))). For each cycle starting at the predicted epoch, place K equally spaced centres across one period. At every phase sample three windows centred one duration before, on, and one duration after the phase. Use the nearest row strictly inside half a two-minute cadence of each offset in a ±0.25-duration grid. For each cycle retain the same offsets across all 3K windows. Require at least five and 70% of nominal offsets. No row may occur twice in the support. Freeze each product digest, cycle count, hash of exact ordered original row indices, matched offset count, unavailable products and both sector choices. Persist the actual indices privately. Require at least two usable cycles. Keep the latest listed sector as baseline even if missing. Choose the most usable cycles, then most matched offsets, then latest sector for the coverage arm. Keep unmeasurable cases in the denominator. Earlier visits may reduce period drift as well as change sampling.

## One reveal

Double-check the manifests, software, locked supports and file identities. Mark the run consumed before reading flux. Use only selected PDCSAP_FLUX rows and their uncertainties. Require finite, strictly positive measurements and errors on the locked rows. An invalid locked sample makes that sector unscorable. No dropping offsets or switching products. Never replace a host. Divide by the median of the locked rows. For each cycle and phase subtract the centre median from the average of the two flank medians in ppm. Take the median across cycles. A trigger requires a unique, strictly positive first-place prediction at phase zero. The secondary persistence rule additionally requires such a win in a strict majority of individual cycles. No threshold search.

For every preselected ten-sector host, apply the existing [exact phase rank calculation](../calibration23/README.md) to all ten visits in order, including missing visits at worst rank and reporting the drop-best sensitivity. The prior sizing family is 164,247 screened stars. Sector independence and exchangeability are unverified. Neither the all-sector nor the drop-best result is a discovery p-value.
