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

## Check the calculation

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
```

The [anonymous votes](votes.json) support the [tally](report.json).
The private files are needed to verify source identity, position,
event selection and photometry. No change to live decisions or
external contact follows from this review.
