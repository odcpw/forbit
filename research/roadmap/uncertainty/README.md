# 05 and 17 · Which deeper eclipses deserve another look?

**17 December 2026 UTC. All 26 research checks passed. The live search
stays unchanged.** We added simulated signals to 384 fresh Kepler light
curves. The full pipeline recovered 177 faint additions against 97 for
the original six-period search. One ordinary control star produced
an apparent extra signal, within the limit of two.

The [previous checks](../rivals/) already reduced the ordinary failures
to that same star on this sample. The new joint fit cleared **27 of 29**
remaining stars in a separate, deliberately difficult challenge.
The timing and coverage checks each cost one correct faint recovery.
They changed no occupied reviews. This distinction matters for deciding
which parts deserve further use.

## What changed on the same observations?

The comparison uses the same search, original measurements and
review capacity for every policy. One correct recovery requires
the period, phase, shorter divisor, repeated eclipses, additional
depth and station checks to agree with the assigned case.
Every column includes the same 384 enrolled backgrounds.

| Before review | Original six periods | Expanded search | Expanded with previous checks | Expanded with all checks |
|---|---:|---:|---:|---:|
| Faint additions recovered | 97 | 179 | 179 | 177 |
| Strong additions recovered | 242 | 250 | 250 | 250 |
| Isolated long periods recovered | 235 | 235 | 235 | 235 |
| Ordinary control stars flagged | 2 | 4 | 1 | 1 |
| Stress control stars flagged | 313 | 312 | 29 | 2 |

The full pipeline gained 82 faint recoveries and lost two relative
to the original. Among the gains, the six proposals lacked a matching
period in 45 cases and a matching phase in 36. One correct proposal
had been available but unselected. The [paired lower limit](../lattice/Methods.md#evidence-before-the-queue)
on the gain is 15.2 percentage points at the one-sided 97.5% level
under the stated intervention assumptions.

Both ordinary controls were searchable on 373 stars. The one affected
star triggered in both controls. Counting it once gives 1/384, or
0.26% of the enrolled set. The [one-sided 97.5% upper bound](Increment.md)
is 1.44% for this experiment. The additional checks cleared zero
more ordinary stars and lost correct recoveries on two. The equal-weight
net change was −0.52 percentage points, with a conservative 95%
interval of −2.10 to +1.09 points. There is no demonstrated net
improvement on ordinary controls versus the previous checks.

## Where the joint fit helped

The [joint model](Physical.md) allows a second short period, alternating
eclipse depths and background oscillations to explain an apparent
extra dip together. It accounts for the correlation between two fits
to the same measurements.

| Simulated alternative | Searched | Expanded calls | After previous checks | After all checks |
|---|---:|---:|---:|---:|
| Alternating eclipses | 373 | 219 | 27 | 2 |
| Two overlapping shorter periods | 373 | 227 | 2 | 0 |
| Coherent oscillation | 373 | 191 | 0 | 0 |

Across the three challenges, 310 of 312 affected stars had every
offending call withheld. The joint fit supplied all 27 incremental
clearances. The new timing and coverage tests supplied none beyond
the previous checks. The [log evidence product](Increment.md) was
124.31 across all affected stars and 9.56 on those remaining after
previous checks. These [constructed alternatives](../rivals/Methods.md)
test specific mechanisms. They do not represent the frequency of
false alarms in the sky.

## Timing accuracy

The [timing fit](Ephemeris.md) used intervening short eclipses in the
early quarters to predict the displacement at the last usable later
eclipse. It propagated uncertainty in epoch, period and short depth
through both blocks. The numbers below compare predictions against
the **actual simulated center**, including timing variations.

| Short train | Measured / eligible versions | Distinct stars measured | Median absolute error before → after, as % of duration | Improved |
|---|---:|---:|---:|---:|
| Fixed period | 206 / 209 | 129 | 6.72 → 0.21 | 201 |
| Varying timing | 215 / 220 | 127 | 6.78 → 1.99 | 168 |

This measures 421 of the 429 correctly recovered expanded versions
before holds. Faint and strong versions can share a star. The 90th
percentile of absolute error fell from 16.40% to 1.28% of a duration
on fixed clocks, and from 17.86% to 6.36% on varying clocks.
The [timing calibration](timing_calibration.py) also measures error
against the underlying linear trend and the fraction within each
predicted uncertainty scale.

[Tracing the failures](Failures.md) shows why better timing alone is
insufficient. One correct faint signal lost support despite an accurate
timing correction. Another was sensitive to the loss of quarter 15.
Both had twice the short period. The remaining false control combined
a known binary with an injected narrow eclipse at a near-commensurate
period. The unmodified observation triggered no extra call.

## What a reviewer would see

Each of seven rotations used one version per star and 40 occupied
reviews per method. The [limited swap rule](../lattice/Priority.md)
can replace at most two margin-ranked reviews per rotation.

| Period choice and ordering | Faint | Strong | Total correct | Off target | Unlabelled |
|---|---:|---:|---:|---:|---:|
| Six, margin | 41 | 233 | 274 | 5 | 1 |
| Six, limited swaps | 49 | 228 | 277 | 2 | 1 |
| Expanded, margin | 38 | 236 | 274 | 6 | 0 |
| Expanded, limited swaps | 51 | 226 | 277 | 3 | 0 |
| Previous checks, limited swaps | 54 | 224 | 278 | 2 | 0 |
| All checks, margin | 42 | 236 | 278 | 2 | 0 |
| All checks, limited swaps | 54 | 224 | 278 | 2 | 0 |

The full policy gained 13 faint reviews and displaced nine strong
ones against the original six with margin order. Removing a whole
star at a time left a net difference of zero to six correct reviews.
Both off-target reviews came from the same star. The 280 occupied
slots covered 233 distinct stars, with 151 eligible calls waiting.
At 32 per rotation the totals were 223 correct versus 222 for the
original. The artificially enriched mixture cannot predict survey
precision.

## Independent observations and decision

The [catalogue panel](Enrollment.md) provided two usable Gaia eclipse
systems out of three enrolled, and 24 historical Kepler binaries.
The assigned shorter period matched one Gaia eclipse period and 14
historical periods. Two historical matches and no Gaia matches
passed the station checks. There were no switches, no additional
calls and no eligible spectroscopic systems. The reference preservation
conditions had no opportunity to distinguish the policies.

**Keep the three checks experimental.** The joint fit has a clear use
against simulated confounders. Timing and [coverage](Coverage.md)
are valuable diagnostics, with measured costs as vetoes. A different
combination would be a new method needing a new blind comparison.
Independent real extra-source evidence remains absent. No discovery,
specialist contact or survey change follows.

## Reproduction

All 384 background files arrived. Eight failed input checks and
three more lacked search support. They remain in the denominators.
One reference input was unusable. Of 3,867 assigned versions, 3,786
had inputs and 3,756 completed the search. The [RTX 3090 run](cost.json)
evaluated 54,161,560 period trials and 2,089,775 supported period and
phase patterns in 1,247.5 seconds with CPU verification. This excludes
archive retrieval, simulation and transfer. Both workers together
spent 226.7 seconds on the new checks, with overlapping work.

From this directory with the [pinned dependencies](../joint17/lock.json),
verify the [anonymous decisions](votes.jsonl) and [report](report.json).

```sh
python -BI audit.py | cmp - report.json
```

The [protocol](Protocol.md), [input lock](lock.json), [assignment
commitment](receipt.json) and [sealed forecasts](seal.json) preceded
the [answer join](join.json). A second private audit checked the sky
separations, all input digests, 384 primary draws, 1,152 adverse
interventions, phase matches, 421 endpoint errors, 112 review
selections, 27 reference slots and all 63 stress-test subsets.
The operator held the key. Repeated timestamps can link versions.
The public recount cannot authenticate private observations and
truth labels or prove operator blinding.

To replicate, work in a fresh study directory with its own commitments.
Follow [enrollment](Enrollment.md), then run `study.py freeze WORK`
and publish the lock before `study.py prepare WORK`. Publish the
assignment receipt. Send the anonymous packet to the station and
use `score_uncertainty.py PACKET INSTALL`. Publish its digest output
before returning the forecasts and cost data for `audit.py --reveal WORK`.
Save the report. Run `breakdown.py WORK` only after reveal.
