# 17 · When the strongest peak hides a shorter train

**Development only.** The [expanded search](../lattice/Generation.md) starts
from the strongest early box fit. If that peak gives no credible series of
short eclipses, the search stops before testing which of the eclipses are
unusually deep. A weaker peak can supply the missing series.

## One additional search

[proposal.py](proposal.py) runs only on `unsupported_train` with no fitted
step. Leave every other decision untouched, including weak or ambiguous
evidence on a supported train.

1. Take the five remaining fits in descending early signal-to-noise order.
   Preserve input order on ties. Stop at the first supported train, even
   if its subsequent excess-depth test fails.
2. Use the existing [event fit](../competing/selector.py) and
   [residual search](../lattice/generate.py) unchanged. They already
   fit a separate line around each eclipse, project out a timing
   derivative, center depths on the median train, and remove slow
   drift when testing each repeating subset. Reuse their support,
   single-event deletion, multiplicity and alias checks.
3. The alternate seed itself is the reference clock during this one search.
   If the winning events coincide with that seed, return its original
   clock. Otherwise return the generated period and phase. Keep the original
   expanded choice if periods agree within 0.02% and epochs within half
   the proposed duration modulo its period. No late comparison between clocks.

```python
candidate, details = propose(t, depth, q, refits[:6], refits[winners[1]], info)
```

Use the time-ordered early arrays from [the original selector](../lattice/experiment.py),
with time in days, quarter through 11, and positive dimming in ppm.
All arguments must come from the same early search. `None` keeps the
expanded choice. Pass a changed clock to the usual fixed-clock checks.
An early switch alone carries no discovery or promotion credit.

## Retired Kepler pilot

The first 100 enrolled [geometry backgrounds](../geometry/Enrollment.md)
supplied four versions each. The same 98 were measurable in each version.
Missing cases receive zero credit. Archived expanded flags and joint fits
replayed identically for all 392 available cases. Count a recovery only
with the assigned period and endpoint phases, correct short divisor,
short and extra fits, and clear station flags, **before** subsequent rival
holds or review limits. These are simulated additions to real backgrounds.

| Procedure | Faint 10% | Strong 50% | Hosts with either control alert |
| --- | ---: | ---: | ---: |
| Expanded search | 52 | 75 | 1 |
| Alternate seed | 54 | 80 | 1 |
| Alternate seed plus wider fit | 54 | 80 | 1 |
| Wider fit plus revised deletion score | 55 | 80 | 1 |

The alternate seed ran on 59 cases. Fourteen supplied a train. Seven
changed clocks on six hosts, all gains. Six selected an existing clock.
One faint gain required a clock absent from the six. No control changed
clock. One host retained both control alerts and a wrong faint call.
Local single-threaded mean added time was 6 ms per available case,
40 ms for triggered cases, excluding input and subsequent vetting.

## Why keep the simpler rule?

On unresolved cases we also widened the local windows up to 2.2 times,
refitted an exposure-integrated trapezoid and corrected a linear timing
drift when supported. This added a control nomination with no recovery
gain. A further variant refitted drift for the winning mask and divided
each deletion contrast by the remaining mask norm. For drift-projected
weighted mask $m$ and drift leverage $h_i$, the squared norm after
deletion is $m^T m - m_i^2/(1-h_i)$. The original full norm deliberately
penalizes dependence on one event. The revised score gained one faint
recovery but also nominated an incorrect faint period. Both incorrect
nominations failed the later joint checks. Dropping the score threshold
from the wider fit reached 56 faint recoveries, but changed nine control
clocks. None of those changes to the fit or score are retained.

Trying more seeds changes the selection process even with unchanged
thresholds. These paired counts informed development. Only a frozen
replay on fresh hosts, including rival holds, broader controls and
equal review capacity, can test a benefit.

## Five closed panels

Run the same proposal on all five [retired panels](../../synthesis/).
Use the first 100 geometry hosts as a replay check and exclude them
from the development estimate. Compare faint and strong paired changes,
ordinary controls and the original seven review rotations at capacities
40 and 32 on the four complete panels. Report the remaining 284 geometry
hosts separately. Keep the same priority rule in both arms. Also
check the later holds where the six checks are available. Retain
missing observations in denominators. A switch alone is never a recovery.

[retired.py](retired.py) checks each historical packet against its
published commitments. It reads only early quarters into the selector
and stages changed clocks for fixed checks. Background versions, including
stress cases and reference stars, share one assignment procedure. All
of these data are retired. The study informs design and sample size
only, even for panels that did not inform the initial proposal.
