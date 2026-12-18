# Which Kepler positions could be checked against TESS full frames?

**260 positions passed the catalogue and separation checks at
20:45 UTC on 18 December 2026.** The [collector](eligibility.py) read
identifiers, positions, quality metadata and prior-use records. It opened
no light curves, consulted no timing results and reserved no stars.
The main survey can use these positions during or after the census.

| Filter, applied in order | Positions remaining |
|---|---:|
| Kepler catalogue | 331,315 |
| Magnitude 11–15, 15 or more quarters, empty planet list, no listed use | 17,271 |
| More than 60 arcseconds from known Kepler uses and earlier exclusion points | 3,601 |
| No other remaining Kepler position within 60 arcseconds | 2,763 |
| More than 1,440 arcseconds from historical wide fields | 2,731 |
| More than 360 arcseconds from historical TESS positions | 2,594 |
| More than 360 arcseconds from current station TESS positions | 429 |
| No other remaining position within 360 arcseconds | 260 |

Both peer cuts remove *both* ends of a close pair. This sacrifices
enrollment in exchange for a simple deterministic separation rule.
The census cannot establish independent noise, detectability, novelty
or actual exposure of a position on a TESS detector.

## Prior use

The [previous census](../synthesis/Methods.md#how-many-kepler-positions-are-left)
provides the checked catalogue, earlier trials, field masks and catalogue
exclusions. The current pass also considers the station's screen and
review indexes, attempts, study reservations, science and comparison
reservoirs, prefetch and light curve cache names, and archive pointers.
For TESS, even a visit with zero usable samples or a watchlist entry
blocks its neighbourhood. TESSCut URLs and the TICA strip reference
positions count as prior uses too.

The [older TESS mask](../round-eleven/timing/visits.py) included every
Kepler catalogue position to keep the samples disjoint. Applying it
unchanged would reject every star by construction. We check and remove
exactly the concatenated catalogue block, retaining duplicate occurrences
from actual prior uses. Historical two-minute pointing lists from sectors
1–96 locate 8,821 of 8,822 prior TIC identifiers, including all 452
previous benchmark targets. Two cached NASA Exoplanet Archive tables
placed the remaining target over 107 degrees from the nearest of these
260 positions. We included both reported coordinates in the recheck.
Unrecorded uses,
proper motion, shared pixels, detector correlations and nearby contaminating
sources still require checks before any real blind study.

An independent Astropy sky match checked all 260 coordinates against
the catalogue. The closest selected pair was 360.31 arcseconds apart,
and the closest current watchlist or visit centre was 361.88 arcseconds
away. The primary exclusion calculation uses unit-vector chord lengths
and full precision coordinates. The narrowest margins make an epoch-aware
pixel check important before enrollment.

## Private replay

Run from this directory with the station data root, operator workspace
and private output path set. The workspace needs the original
`reserve10/blind`, `bench05` `sixhours18` and `reserve5/physical` metadata archives. Input
hashes and the private catalogue block are checked before selection.
Keep the station stream and manifest private. On separate machines,
pipe the collector over a private connection.

```sh
set -eo pipefail
python -BI eligibility.py collect "$DATA" |
  python -BI eligibility.py select "$WORKSPACE" "$PRIVATE/positions.json"
python -BI eligibility.py collect "$DATA" |
  python -BI eligibility.py recheck "$WORKSPACE" "$PRIVATE/positions.json" \
    --sha256 "$FROZEN_SHA256"
```

The first read covered 20:45:04–20:45:23 UTC across independently
changing files and databases. Its live stream SHA-256 was
`8a1c2527faa40445d70741ffb6ff9b17fd0adf19d479ebd7902fd032200bca18`.
The private positions SHA-256 was
`90f6c39a8f8ba2bcd030564f5930e7d5eddea0e55e043cf037d13f81ce031aff`.
A second pass ending at 20:45:59 UTC retained every position despite
two fewer initially unused stars. Fresh runs can change these counts.

Recheck before enrollment. A stale position causes a nonzero exit and
the original list stays unchanged. Never silently substitute a new star.
A future test needs an explicit reservation reconciled with all active
workers, a record of common detector exposures, and a final check for
intervening use before revealing outcomes. This preflight alone
does not establish blind validation.

## Full-frame footprint and intervening use

The [projection](footprint.py) used tess-point 0.9.5.post1 on the private
coordinates. We considered sectors 1–96, demanded an interior footprint
away from detector boundaries and verified camera and detector against
the nearest two-minute target inside 0.75 degrees. A coordinate within
three arcseconds of a two-minute target counts as a possible direct match.
This is a geometric check. No photometry was requested for this pool.

The [original projection](footprint.json) has 2,426 qualifying position
and sector pairs, with at least two sectors separated by at least 14
sector numbers for all 260 positions. Six positions were close to a
two-minute target. Sixty projected visits fell too close to a detector
boundary and two lacked a matching field check. Geometry does not
guarantee an exposure, usable quality or detection power.

At 20:52 UTC the [later exposure check](recheck.json) rejected the
list. One position no longer passed while the broad survey continued.
The 259 survivors are a time-specific upper bound. No objects were
swapped into the original list. Do not score or reserve an old roster
without a new audit.

With tess-point on the operator's Python path, this command writes a
private position-to-sector map and prints anonymous counts.

```sh
python -B footprint.py "$PRIVATE/positions.json" "$WORKSPACE/bench05/lists" "$PRIVATE/projection.json"
```
