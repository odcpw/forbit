# 17 · The next 16 long-period alerts

**Fourteen of 16 have shorter repeats.** The original vetting procedure
flagged ten alerts and left six incomplete. None passed. Two alerts had
appeared as binary reference stars. Even after excluding both and two
more near previous benchmark positions, ten of 12 had shorter repeats.

These alerts were processed from 17 December at 10:49 UTC until
18 December 2026 at 09:19 UTC. The observations are historical.
This follows the [earlier 22 alerts](../extended/) using the same
[criteria](Protocol.md). A shorter variation could coexist with a real
longer-period transit.

## All alerts count

We verified all 16 archived curves against the original file sizes
and hashes. We reproduced **201 early and 86 later events**. Remove
the predicted long-period dips, choose a shorter period dividing the
original using the early quarters, then test for intervening dips in
the later quarters. Require positive depths in both apertures and
signal-to-noise ratios of at least six early and three later.

| Outcome | All 16 | Exclude two earlier references | Also exclude two within 60″ |
|---|---:|---:|---:|
| Repeats with a compatible catalogue binary | 6 | 4 | 3 |
| Repeats with another compatible KOI false positive | 1 | 1 | 1 |
| Other shorter repeats | 7 | 7 | 6 |
| Too little later coverage | 1 | 1 | 1 |
| Weak later result | 1 | 1 | 1 |

Every shorter repeat beat both shifted controls. The catalogue test
takes precedence in the order shown. It compares periods at the
same identifier against the historical [binary catalogue](https://keplerebs.villanova.edu/)
and the station's [KOI records](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html).
An absent match does not establish novelty.

The minimum separation within the new list was 2,129″. The closest
previous-day alert was 1,035″ away. The exclusions refer to the
3,202 previously used or reserved Kepler positions. They cannot rule
out common exposures, distant copies of the same signal or shared
instrumental effects. The same telescope and historical selection
process underlie both days.

## Why one case needs a closer look

Only anonymous row 1 met the follow-up condition. Its best period
division by three produced an early score of 4.185 and a later
score of 2.154. But the separate check within the same curve
for a secondary eclipse had already flagged it. Combining the two
intervening phases can hide unequal dips. The low combined score
does not make this a planet candidate.

Row 7 lacked a measurable later comparison. We keep this case
unresolved. Missing data cannot support the long period.

## Splitting the two intervening phases

A clock at a third of the proposed period predicts two dips between
each pair of original events. We [examined these separately](Apertures.md)
after the combined test closed. The columns give depth in parts per
million from the point-source fit, followed by its signal-to-noise ratio.
Use the same width at the two exact phases.

| Phase | Early | Later |
|---|---:|---:|
| Main dip | 47,248 / 37.67 | 45,189 / 17.82 |
| One third | 90 / 0.25 | −409 / −0.91 |
| Two thirds | 10,276 / 10.97 | 5,091 / 4.28 |
| Early fitted secondary, own width | 8,609 / 7.33 | 8,324 / 11.99 |

Only one of the two intervening dips repeats convincingly.
The [aperture study](apertures.json) is consistent with unequal
eclipses. It cannot tell us which star produced them. This is
a useful failure case for any rule that pools all intervening events
before deciding whether to remove a short period.

**The standard Kepler files belong to another star.** The original
pixel target is 22.09 arcseconds from the faint source. We verified
18 light curves and their 18 corresponding pixel files. Just seven
of 17 original events dimmed in both standard aperture reductions
of that other target. Across the quarters with coverage and a
measurable difference image, its brightest local difference was
closer to the original pixel target in all 14 primary and 13
secondary comparisons. Median distances to the faint source were
23.20 and 27.09 arcseconds respectively.

The difference image method picks the strongest local change even
when it is noise. These offsets cannot by themselves place the
eclipses on the brighter star. The aperture and pixel checks use the
same Kepler exposures. They leave source identity unresolved.

## What TESS can test

Of the 11 archived sectors, four cover a predicted primary and
five cover a predicted secondary. Two miss both events. All nine
[windows](windows.json) pass the [sampling requirements](Windows.md),
although one secondary has only 207 of 283 expected samples.
These are opportunities to check the same system with a different
instrument. This first step used only TESS coordinates and times.

The original search and the Kepler timing fit disagree by up to
10.09 hours by the last visit. We injected unit dips into the time
grid and fit an offset, a slope and the fixed Kepler prediction.
If the original search is right, three of the four primary visits
would return a **negative** fitted depth. The displaced dip would
pull down the surrounding baseline. By comparison, omitting any
one of the 17 Kepler events preserves at least 91% of the fitted
depth, and refitting with clipped data preserves about 99% or more.
The [direct fits](response.json) reproduce the response ranges from
the original projection. These are conditional sensitivity checks,
not measurements of TESS brightness or probabilities for the clocks.

## What TESS actually saw

**No convincing independent repeat.** The [off-event injections](Sensitivity.md)
show why the faint star remains unresolved. In 952 control windows,
adding a main dip at the expected faint-star scale moved only two
more windows above the comparison level. The same fractional dip
on the much brighter star, arriving on time, cleared it in all 952.

The [measured depths](measurements.json) are in electrons per second,
**faint / bright**. Positive means dimming. The last column is the
same-sector 97.5th percentile from shifted windows, using the refitted
clock's filter. The original search column is a timing sensitivity
check using that same comparison level.

| TESS sector | Event | Kepler refit | Original search | Comparison level |
|---|---|---:|---:|---:|
| 15 | primary | −3.34 / 5.21 | 0.80 / −0.23 | 32.47 / 56.79 |
| 41 | primary | −0.79 / 5.16 | 0.98 / −2.73 | 12.82 / 30.84 |
| 55 | primary | 3.55 / −1.64 | −3.74 / 5.76 | 11.46 / 31.48 |
| 75 | primary | 1.53 / −5.62 | −3.45 / 1.63 | 14.99 / 29.72 |
| 14 | secondary | 0.19 / −35.03 | 30.21 / −55.48 | 20.92 / 52.33 |
| 40 | secondary | −4.52 / 1.49 | 27.94 / −42.10 | 27.26 / 35.84 |
| 54 | secondary | −4.04 / 4.87 | −3.48 / 5.75 | 52.95 / 118.71 |
| 74 | secondary | 5.58 / 3.19 | −35.05 / 22.10 | 20.80 / 30.47 |
| 80 | secondary | −1.94 / 5.14 | 4.76 / 1.85 | 54.31 / 109.69 |

No refitted prediction exceeded its comparison level at either
position. The bright star lacks the large dips that equal fractional
depths would predict. Smaller or diluted eclipses remain possible.

**Two apparent exceptions at the original search times fail a light
budget check.** In sectors 14 and 40 the faint estimate exceeds its
comparison level while the bright estimate moves the other way.
These are also the two visits with a one-column discrepancy in the
off-event peak. This suggests checking the light attributed to each
position. It does not establish the cause.

The faint star supplies about 7.76 electrons/s in the catalogue model.
After seeing the results, we bounded the contribution it could make
even if it disappeared. For signed temporal weights `w`, any loss in
each exposure between zero and total flux `F` contributes at most
`F × sum(max(w, 0))`. This accounts for the fitted baseline and slope.
Both [bounds](budget.json) are about 8.05 electrons/s, well below
30.21 and 27.94. The faint star alone cannot account for those fitted
values under this model. Noise, neighbours and imperfect image models
can add to them. This diagnostic changes no detection rule.

## What higher resolution adds

[ZTF and Gaia measurements](Sparse.md) give a different constraint.
Four of five sampled ZTF cycles dimmed near the faint position,
with a median dip of 11.25% at the refitted Kepler prediction.
One Gaia visit in a sixth cycle also dimmed. None of 91 other
well-sampled ZTF phases was as deep in a retrospective check.
The alternate search timing gives a weaker result. The independent
measurements support an eclipse-like signal in this field.

We [compared the same ZTF exposures](Sparse.md#did-nearby-stars-dim-too)
with nearby stars. After correction, the median primary dip was
10.78%. A separate fit to the images favoured the faint position
over two much closer neighbours in all five cycle medians. These
are two analyses of the same observations. The identity, cause and
novelty of the signal remain open.

## Check the calculation

The TESS sequence preserves the [plan](https://github.com/odcpw/forbit/commit/fc21ef0),
[model and forecast hashes](https://github.com/odcpw/forbit/commit/4da18c0),
[off-event calibration](https://github.com/odcpw/forbit/commit/9012dbe)
and [sealed measurements](https://github.com/odcpw/forbit/commit/99514c5).
A second calculation fitted the time series for each pixel first.
It reproduced both positions for 18 event fits and the comparison
levels from 1,995 control pairs. These use the same exposures.

The public trail includes the [roster and criteria](https://github.com/odcpw/forbit/commit/eaebb4a),
[analysis and overlap](https://github.com/odcpw/forbit/commit/4a3bd8d),
[early choices](https://github.com/odcpw/forbit/commit/4c5ca22) and
[paired outcomes](https://github.com/odcpw/forbit/commit/5a06d31).
The archived alert ephemerides were already selected using historical
observations. The new divisor choice used quarters through 11 only.
An independent operator calculation matched all 62 measured early,
later and shifted comparisons at the chosen periods plus two missing
comparisons. Run this public recount from this directory.

```sh
python -BI repeat.py | cmp - report.json
python -BI source.py | cmp - aperture-summary.json
python -BI windows.py | cmp - coverage.json
python -BI calibrate.py | cmp - noise-summary.json
python -BI budget.py
```

The [anonymous votes](votes.json) support the [tally](report.json).
The private files are needed to verify source identity, position,
event selection and photometry. No change to live decisions or
external contact follows from this review.
