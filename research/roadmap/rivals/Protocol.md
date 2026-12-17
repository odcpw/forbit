# 05 and 17 · Can we tell a second dip from an ordinary eclipse?

**One challenger. One fresh comparison.** On the [closed
sample](../lattice/Failures.md), the expanded period search and its
comparator both sent five control stars for extra-depth review.
Two calls involved a wrong shorter period. In three cases most of
the excess came from the original light. This motivated three checks.
Their apparent success on those five stars is development evidence.

## Fixed comparison

Keep the [preceding protocol](../lattice/Protocol.md), including
all 19 requirements, with the following additions.

1. [Enroll](Enrollment.md) 384 **new** Kepler backgrounds and
   [71 new binary references](Binaries.md). Include the original seven
   tracks, all four divisor bands, fixed and varying timing and the
   two original negative controls. Add three [stress
   controls](Methods.md) per background. Keep 3,911 assigned slots
   even if their photometry fails inspection. No replacements.
2. Freeze all code and conditions, then bind the acquired files before
   creating any new scenes. Run the [same CUDA and Astropy
   search](../lattice/experiment.py) for every supported track. Both
   period selectors see quarters through 11 and submit just one clock
   each for later checks. No clock changes after verification.
3. Keep the six-period rule as the primary comparator. For every
   accepted expanded extra call, **including when both selectors
   agree**, run all three tests. One tests [separate events of rival
   short periods](Short.md), one tests [alternating eclipse
   depth](Parity.md), and one tests [oscillations estimated outside
   eclipses](Background.md). All receive only a single observation,
   its submitted clock and fit. A hold by any test removes the extra
   call from the experimental queue. An abstention leaves it alone.
   Retain all submitted periods, diagnostics, flags and measured depths.
4. Score the expanded policy both before and after these checks. Record
   every combination of holds to see which tests cover the same cases.
   Only the union of the three holds is the challenger. Do not select
   a winning subset using these data.
5. Use the same seven [keyed review rounds](../lattice/Protocol.md#equal-numbers-of-occupied-slots)
   for the original tracks. The stress and catalogue controls stay
   outside the queue. Compare the six-period, expanded and checked
   expanded pools. Apply both the margin order and the same
   [limited swaps](../lattice/Priority.md) to each. Use the smallest
   of 40 and the eligible counts across **all three** pools in a round.
   Repeat at 32 for a descriptive pressure test. Report the number of
   reviews that would have been occupied without the holds. Removing
   a candidate must never earn credit by shrinking the queue.
6. Report all three real reference groups separately. A hold can
   withhold an additional signal, but cannot change the estimated
   shorter period. No independent extra-depth labels are assumed on
   these stars. Zero differences between clock choices are uninformative.

## Required outcomes

The previous [19 checks](../lattice/Protocol.md#requirements-fixed-before-scoring)
use the six-period comparator with margin ranking against the checked
expanded rule with limited swaps. The priority-only checks use checked
expanded with margin ranking as their comparator. The pre-review
outcome retains the period, phase, divisor, station and two-block
requirements. A held call earns no faint or strong credit. The
original two-control harm count remains the union by host on the
pure and varying tracks. It must be **at most two of 384**, regardless
of the results on the additional controls.

Seven further conditions must all hold.

| New requirement | Limit |
|---|---:|
| Stars losing a correct expanded faint or strong recovery to a hold | ≤4 of 384 |
| Stars with all three new stress tracks searched | ≥359 |
| Evidence product for fully resolving more than half the affected stress hosts | ≥40 |
| Previously available review slots lost to holds at cap 40 | Zero |
| Total correct primary reviews versus unchecked expanded with limited swaps | No decrease |
| Off-target primary reviews versus the same policy | No increase |
| Faint reviews retained versus that policy | ≥90% |

The stress evidence uses **one** outcome per star, including every
remaining extra call on its three stress tracks. See the
[derivation](Methods.md#what-counts-as-a-solved-case). The three
controls model specific alternatives. They do not establish a natural
false-positive rate and do not replace the ordinary safety threshold.

## Custody and interpretation

Commit the anonymous assignment digest before scoring. Only times,
fluxes, reported errors, aperture measurements, quarters, opaque
tokens and integrity records reach the scorer. Do not compare tracks.
Commit the full forecast, cost, receipt and public decision digests
before joining any labels. The operator retains the keys. Repeated
timestamps could link versions and there is no independent custodian.
One reveal. A technical interruption may resume with identical code
and inputs. Close the cohort after scoring, whatever the outcome.

Public data include anonymous decisions, normalized scores and group
matches. The private observations and exact clocks are required to
audit the join itself. The [recount](assess.py) verifies the digests
and reproduces the reported statistics. In its budget output the
`expanded` cells refer to **checked** results, with the unfiltered
comparison reported in `unguarded`. In per-track summaries
`expanded` counts eligible calls before the checks and `survived`
counts those remaining.

Only this research comparison can pass. Guarded holds are study
decisions, never automatic rejections from the survey. Any production
proposal would also need independent evidence on real extra signals
and a workload assessment. No discovery, outreach or live changes
follow from these simulations.
