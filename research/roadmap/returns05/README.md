# 05 · Can we pick a better time to check a period?

**18 December 2026 · Stop this version.** Choosing a visit using five
possible period offsets supported two more catalogue matches and three
more disagreements. It also required two extra reviews of unchanged
stars and lost seven correct single-eclipse injections. Only coverage
passed the [six predeclared checks](Protocol.md). The live survey is unchanged.

## What repeated in later TESS observations?

We obtained all 372 planned light curves for 227 previously studied
stars. The new evidence consists of later measurements. The stars and
their reference periods were already known. Each procedure could use
one visit to support the original period. It could also withhold support.
The second and third procedures used offsets of 0, ±125 and ±250 parts
per million around each earlier period.

| Sample | Enrolled | Early period agrees | First visit, nominal | First visit, five offsets | Selected visit, five offsets |
|---|---:|---:|---:|---:|---:|
| Gaia spectroscopy, all | 117 | 37 | 21 / 4 | 24 / 8 | 23 / 7 |
| Main group | 102 | 24 | 14 / 3 | 15 / 7 | 14 / 6 |
| Short periods | 6 | 5 | 2 / 0 | 3 / 0 | 3 / 0 |
| Gaia photometric group | 9 | 8 | 5 / 1 | 6 / 1 | 6 / 1 |
| Unchanged comparisons | 110 | — | 6 alerts | 7 alerts | 8 alerts |
| One injected eclipse | 110 | 59 | 31 / 10 | 23 / 12 | 24 / 11 |
| Two injected eclipses | 110 | 47 | 29 / 17 | 32 / 11 | 30 / 10 |

Pairs count supported agreements / supported disagreements within
the original 1% rule. A disagreement can be caused by a different
physical signal or an ambiguous period. The last three rows reuse the
same 110 backgrounds. Reviews on unchanged stars have unknown truth.
First visits were usable for 116 real systems and 106 backgrounds.
On the 117 real systems the selected procedure also recorded 80
contrary results, six ambiguous and one unmeasured.

* Versus nominal, four matches were gained and two lost. Four
  disagreements were gained and one lost. The two net matches came
  from the small secondary groups.
* Of the 62 systems with two usable visits, the rule switched 12.
  Compared with five offsets on the first visit, it removed one
  agreement and one disagreement and added no support.
* Only 44 of the 117 systems had a match on either early proposal.
  Eight had a matching rival, including one with both periods within
  tolerance. Improving the time of a revisit cannot supply a missing
  proposal when the rule can only endorse its original choice.

## After the test · What happens between offsets?

The [continuous check](interval.py) uses the frozen direction, times
and predicted shapes only. It leaves every original decision intact.
For 110 real cases above the separation threshold, **13** admit an
offset where the noiseless winner falls below the fixed decision
boundary. In **three** the rival can cross it in the other direction.
These sets can overlap. Only **91** retain the original minimum distance
of 1.645 from the boundary on both sides throughout the interval.
These are possible failure modes of a model. The true offsets and the
cause of any observed disagreement remain unknown.

For a relative period shift $e$, a fitted eclipse at $c$ moves to
$c + (c - t_0)e$, where $t_0$ is the early pivot. Each integrated box
at sample $t_i$ is piecewise linear in $e$. Its slope changes when
the moving center passes $t_i$ plus or minus either half the sum or
half the difference of duration and bin width. Daily projection is
linear and symmetric, so project the fixed direction once, accumulate
all slope changes in order, and evaluate the extrema at the endpoints
and slope changes. This costs $O(K\log K)$ for $K$ changes. Verify
against direct evaluation at the extreme and all five original offsets.
A separate direct scan of every breakpoint for 40 simulated profiles
agreed within $1.1\times10^{-10}$ in projected units.

The [interval counts](interval.json) apply to one fixed direction per
case. A different direction might separate overlapping projections.
Even a perfect check here would cover only the assumed box shapes
and linear ephemeris over this interval. Future tests should first
measure how often the correct period enters the early proposals.
Any use of the continuous check for selection requires new data.

## Recount

The public record has [early predictions](https://github.com/odcpw/forbit/commit/9763bad9f6f68f21847b6a1f660af0a1f790d5fa),
[assignments](https://github.com/odcpw/forbit/commit/7603b27498b8434a794e06a7864e4c008f7988f8),
[visit choices](https://github.com/odcpw/forbit/commit/ba04c135fc945039ccf9f3ad324045a136e40b40)
and [scores](https://github.com/odcpw/forbit/commit/d457386a6ba29c43ed5a0774e9e473ae333f2538)
committed in that order. Run from this directory with the research dependencies.

```sh
python -BI report.py | cmp - report.json
```

This verifies the chain through the anonymous paired records and
regenerates the [counts and verdict](report.json). An independent
operator recount rebuilt all 447 joined cases from the original
assignments and sealed results. Rechecking identities, late products,
interval calculations or the private join requires the operator inputs.
The same operator controlled the observations and scoring.
