# Which event did the telescopes observe?

**Coverage study, 15 December 2026.** Three [previously linked hosts](../../round-five/README.md) have both TESS event images and TESS–Keck velocity observations. All three have one matching published planetary orbit under the timing checks below. One also has ground observations matching at least two predicted transits. That host is a useful follow-up prospect. These are known systems. The archive check never fits real velocity amplitudes, light curves or pixel values.

| Sample | Hosts | Eligible published timing | Unique event match | Ground timings available | Ground support across ≥2 cycles | Velocity phase support |
|---|---:|---:|---:|---:|---:|---:|
| TESS–Keck sample | 50 | 17 | — | 4 | 2 | 16 |
| Of those, also linked to TESS event images | 3 | 3 | 3 | 2 | 1 | 3 |
| Separate TESS images with planet reference labels | 129 | 82 | 74 | 50 | 45 | — |

The middle row is a subset of the first. Count one host if any single planet meets the specified conditions. Image rows require a unique event match before the ground and phase checks. Both hosts in the first row with ground support also have velocity phase support on the same planet. The [aggregate record](summary.json) includes input digests.

## How the links are checked

1. [Replay the sky masks](bridge.py) independently with Astropy on the private round-five snapshot. Check ledger hashes, reserved TICs, 360-arcsecond exclusions and totals against the earlier release. Recover the three common hosts by TIC and position within three arcseconds. No new targets replace exclusions.
2. Use all available [NASA Planetary Systems references](https://exoplanetarchive.ipac.caltech.edu/docs/API_TD_columns.html), including non-default publications. The three linked defaults specify only BJD. Require BJD-TDB explicitly, finite positive errors on the period and epoch, no limits, a consistent Gaia DR3 identifier for each planet, a common TIC and positions within three arcseconds. For velocity hosts require agreement with the Gaia identifier already on file. This is still a catalogue association. Several references can use the same underlying observations.
3. Convert the fixed [TESS event epoch](https://heasarc.gsfc.nasa.gov/docs/tess/Target-Pixel-File-Tutorial.html) to BJD-TDB by adding 2,457,000 days. Retain one planet name for which every eligible reference agrees with the listed event period within 0.02% and epoch within 2% of one cycle. Include three times the larger reported error on each side of the catalogue period and epoch. For cycle number *n*, add the epoch allowance and |*n*| times the period allowance. No independence of period and epoch errors is assumed. Treat the event listing itself as fixed. This is a lookup tolerance with a stress margin, with no calibrated confidence attached.
4. Read only the ground **exoclock** entries from the [ExoClock IV mid-time file](https://doi.org/10.17605/OSF.IO/WPJTN). The [release paper](https://doi.org/10.3847/1538-4365/ae3238) describes the mixed observation sources. Drop ambiguous observation IDs, require exact planet names after removing spaces and compare every retained ground time against every eligible reference. Add three times the ground timing uncertainty to the same prediction margin. Each reference must cover at least two different transit cycles and every retained time must fall within the tolerance. Missing coverage or a mismatch can arise from aliases, variable transit times, large uncertainties or naming differences. Do not use it to reject candidates.
5. Use only timestamps, instrument and row identities from the [TESS–Keck Survey](https://arxiv.org/abs/2405.14786). Keep the first visit of each integer BJD per instrument. Require eight dates on one instrument. Check the full sample and every deletion of one date. Each remaining baseline must span at least one period including its uncertainty. The same instrument must support all eligible references for that planet.

Ground timings offer different telescope measurements. They may have informed the published ephemeris, and their source assignments may depend on the same prior identification. A catalogue match cannot locate the dimming star. Source-resolved imaging, epoch propagation, evidence provenance and independent adjudication remain necessary. **Zero cases are admitted to the blind trial.**

## Why the velocity dates matter

For the circular orbit planning diagnostic, form two columns of sine and cosine at the predicted period. Remove a free offset and linear trend at the recorded times by orthogonal projection. The smallest singular value of the two residual columns measures how well even the least observable phase survives this subtraction. A common change of epoch only rotates those columns.

For period *P*, period allowance *d*, times *t* centred on the full schedule midpoint and a two-minute timing perturbation *u* in days, each row can move by at most

```text
b(t) = 2π (|t| d/P + u) / (P − d)
```

This follows by bounding the phase change and using chord length ≤ arc length. The fixed trend projection cannot enlarge the perturbation. Subtract the Euclidean norm of these row bounds from the smallest singular value. Require the result to be at least √(*m*/8) for *m* surviving dates. This exploratory threshold corresponds to one quarter of the ideal uniformly sampled information in the weaker direction. The extra two minutes stress the phase calculation only. The TKS table labels dates BJD, so an actual fit would first need confirmation of the time standard. Equal weights, circular motion and a single clock leave heteroscedastic errors, eccentricity, stellar activity and other bodies for future work.

## A real ambiguity in the old rule

[The development example](cadence.py) uses the same simulated target dip in two registered detector orientations. Twelve synthetic velocity visits at 1 km/s formal uncertainty sample a 120-day trial period. Compare a 17.5 km/s circular signal against a linear velocity drift. No random noise was added. The additional rule requires phase support, then checks the fixed circular amplitude again with a free linear drift and the earlier five-error margin, including after each single-date deletion.

| Schedule | Injected velocity | [Earlier diagnostic](../../round-four/physical/attribution.py) | Would retain mass review |
|---|---|---|---|
| Two clusters near opposite quadratures | Linear drift | Inspect mass | No |
| Same clusters | Circular orbit | Inspect mass | No |
| Spread across phases | Linear drift | Conflict | No |
| Spread across phases | Circular orbit | Inspect mass | Yes |

Sampling only the apparent extrema can make a long-term trend look like evidence that the transit has a massive companion. The extra requirement also withholds a genuine circular signal under that schedule. This constructed example motivates observing at intermediate phases. It supplies no estimate of error rates and changes no production rule.

## Repeat

Use the [round-five environment](../../round-five/README.md). From this directory the first command is a self-contained development demonstration using adjacent repository code. The second needs the saved private round-five directory and two bulk input files in a separate directory outside Git.

```sh
python -BI cadence.py
python -BI bridge.py --reserve "$RESERVE5" --root "$PRIVATE" | cmp - summary.json
```

Add `--fetch` to the second Python command to obtain missing bulk tables. No selected names, positions or identifiers are sent. NASA's live table can change between requests. A different digest represents a different snapshot. Retain both files privately. A repeat is a reproducibility check only.
