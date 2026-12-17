# Did the star dim between the predicted eclipses?

**18 of 22 extended Kepler flags showed shorter repeats after masking the
original dips.** The routine secondary and aperture checks flagged 12
and left 10 incomplete. No case cleared those checks. This is a retrospective
investigation of one day of alerts. It cannot validate a new filter.

The window runs from 16 December 2026 at 10:49 UTC to 17 December at
10:49 UTC, end excluded. These dates refer to processing. The photons
were recorded by Kepler years earlier. The [selection](cohort.py) links
each notification to its exact screen and profile. We verified byte
counts and SHA-256 digests for all 22 [KBONUS-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg)
light curves and reproduced all 238 early and 101 later event records.

## A shorter explanation

For a period P and epoch h, try periods P/n down to 0.45 days for
integer n ≥ 2. Remove data within 1.25 original durations on either
side of every predicted long event **before** fitting or testing. A
proposed short period must explain other measurements. Use the original
epoch and the smaller of the original duration and 19% of P/n.

Rank alternatives by early signal-to-noise on quarters 1–11 using the
[existing paired-aperture estimator](../../../station/vetting.py). Evaluate
only the winner on quarters 12–17. Count a repeat when both flux estimates
dim in both windows and the PSF signal-to-noise reaches six early and three
later. Compare its later score to the scores one quarter-cycle either side.
Gaps are missing data. Many trial periods share phases and flux, and adjacent
dips may be correlated. These scores do not give false-alarm probabilities.

| Outcome | Stars |
|---|---:|
| Repeat beats both shifts and matches a catalogued eclipsing binary | 5 |
| Same, with an additional KOI false-positive period and no binary match | 1 |
| Repeat beats both shifts, neither catalogue explanation above | 11 |
| Repeat, but a shifted control scores higher | 1 |
| Insufficient later coverage | 1 |
| Weak or reversed later measurement | 3 |

Catalogue comparisons use the historical [Kepler Eclipsing Binary Catalog](https://keplerebs.villanova.edu/)
and the [NASA cumulative KOI table](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html)
recorded by the station. We check the same star for P within 0.01% of
an integer multiple of a listed period. All five binary matches also
have a KOI false-positive match. The catalogue and photometry can share
observations. The absence of either match cannot establish novelty.
A short variation may coexist with an unrelated long event.

## Closer inspection of the three weak or reversed cases

For each available event quarter we examined standard [Kepler light curves
and target pixels](https://archive.stsci.edu/missions-and-data/kepler).
All 15 measured dips were positive in both the ordinary and corrected
aperture flux. This compares reductions of the same exposures. No new
observing epoch was added.

| Anonymous row | Early + later dips | Standard files covering dips | Pixel similarity range |
|---|---:|---:|---:|
| 7 | 3 + 1 | 4 of 4 | 0.998–0.999 |
| 13 | 4 + 2 | 6 of 6 | 0.067–0.966 |
| 16 | 6 + 4 | 5 of 10 | 0.802–0.995 |

For each dip use the centre half-duration on either side and compare
with the equally weighted means of the two shoulders at 0.85–2.5 durations.
Pixel similarity is the cosine between the aperture image on the shoulders
and its difference from the centre image. The calculation keeps the same
quality-zero light-curve cadences across products. It cannot resolve
blends or establish the host.

Row 7 has only one later event and strong variability outside the dips.
Row 13 has two especially dissimilar difference images. Row 16 has uneven
depths and gaps in the standard archive. The [records](votes.json) include
the largest normalized Lomb–Scargle power on 0.02–4 cycles per day outside
the dips and counts of same-quarter comparison placements at least as deep
as each observed dip. Placements overlap, so these counts are descriptive.

## Recount and scope

Run `python -BI recount.py` here for the public tally. Each intervening
window stores its number of usable dips, PSF signal-to-noise and a flag
indicating positive mean depth in both reductions. The two control scores
use the same later mask.

The operator can run `cohort.py` at the original station snapshot and
retain stdout as `sample.json`. [Replay](replay.py) takes that private
directory, including the original `kebc` snapshot, screen files under
`fits/<screen digest>.fits`, the standard `*_llc.fits` files under
`standard/` and matching `*_lpd-targ.fits.gz` files under `pixels/`.
Run `python -BI replay.py "$work" | cmp - votes.json` with NumPy, SciPy
and Astropy. The output commits to the 30 supplementary files by digest.
Target identifiers and actual photometry remain private.

The full alerts had already been selected using later quarters. We
inspected alternatives including freely fitted epochs and wider widths
during development. These reused stars cannot serve as fresh blind
validation. No promotion or outreach follows from this check.
