# Can a second dip be distinguished from an unequal eclipse?

**18 December 2026 · The new shape test passed all eight research
requirements.** On the same 384 Kepler backgrounds, the old procedure
identified 21 correctly timed displaced dips. The new one identified
**263**. The signals were planted. A real asymmetric eclipse can have
many causes. This experiment leaves the live search and review rules
unchanged.

Imagine light dimming at regular intervals. At every other minimum a
small second dip sits off to one side. Could a single eclipse that
arrives a little earlier, lasts longer or lies on a changing background
explain it? We tested whether the extra feature remained after fitting
those alternatives. The [profile](Profile.md) chooses a period, phase,
width and side using early Kepler data through quarter 11. Only the
winning proposal can be checked on later quarters. It cannot be replaced.

## What happened on new data?

The [protocol](Protocol.md) required the long period to agree within
0.02% and the first and last nominal centers to agree within half a
duration. A misplaced flag counts against the method. All denominators
include missing measurements unless shown separately.

| Outcome | Prior shape test | New procedure |
|---|---:|---:|
| Correct displaced flags / 384 | 21 | **263** |
| Wrong period or phase flags / 384 | 0 | 0 |
| Coincident dips flagged / 384 | 0 | 0 |
| Shifted, unequal binary eclipses flagged / 384 | 0 | 0 |
| Hosts flagged on either ordinary control / 384 | 0 | 0 |
| Hosts flagged on any of four stress controls / 384 | 0 | 0 |
| Historical binaries flagged / 24, extra source unknown | 0 | 0 |

Of the displaced cases, 17 were correct under both procedures,
246 only under the new one and four only under the old one. All four
losses occurred before the new method made a nomination. The net
difference was **63.0 percentage points** with a conservative paired
95% interval of **55.4 to 69.3**. The log evidence score was 96.97,
above log(40). This is evidence for recovery in this particular
randomized task. The controls reuse backgrounds and cannot be
counted as independent stars across rows.

## Why the gain is so large

The earlier diagnostic waited for the main search to accept an extra
pulse at a two-to-one period ratio. The new procedure starts earlier,
considers several periods and also tests their halves and doubles.
It fits a separate background per event, removes sensitivity to small
changes in the primary eclipse and checks that a separate symmetric
fit to alternating events still leaves the same feature.

| Step on the displaced version | Cases left |
|---|---:|
| Assigned | 384 |
| Usable input | 379 |
| Completed search | 375 |
| At least one submitted period within tolerance before local refinement | 341 |
| Early nomination, all correctly aligned | 307 |
| Complete late profile | 273 |
| Flag after both late checks | **263** |

The steps were nested in this sample. Local refinement could in
principle rescue an initially inaccurate period. Among the 263 flags,
141 used an original period directly, **118 halved an original
period** and four used the extra proposal directly. None required
doubling. A winning period's origin does not tell us what would have
happened had that choice been removed.

On successful cases the median fraction of template information
remaining after the nuisance fit was 0.739 early and 0.740 late.
This is a local geometric quantity conditional on success. See
[how it is calculated](Profile.md) and the [cross-study recount](../../synthesis/summary.json)
under `panels.geometry.profile`.

When given the hidden period, phase and width after scoring, the prior
diagnostic flagged 201 displaced cases. Among the 375 searchable
versions, 165 passed both that diagnostic and the new blind test, 36
only the supplied test, 98 only the new test and 76 neither.
The comparison changes both the search opportunities and the fit.
It cannot isolate the effect of the mathematics alone.

The secondary depth was 40–65% of the primary depth, offset by
0.65–0.83 primary durations, in a deliberately favorable range of
[simulations](../detuning/Interventions.md). The separate, faint
**nearly coincident** addition is only 10% and has a different endpoint.
The shape test flagged none of those. There is no evidence here for a
comparable gain on small planets, unknown shapes or natural binaries.

## What remained unresolved?

The parallel [drifting-eclipse challenger](../detuning/) again failed
its own test. Both variants passed the earlier 26 requirements.
Of seven additional conditions, six passed. The challenger cleared
one spurious call and introduced another, leaving one in each variant.
Both recovered 229 correct additions in the paired positive versions.
The evidence product was 0.75 against a required 40. At both review
capacities the occupied slots were identical.

The six existing checks after period expansion recovered 164 faint
additions against 90 for the six-period baseline. The drifting
challenger recovered 165. The shape diagnostic changed none of those
votes. Of 24 historical binaries, 23 had data. The main selectors
each matched 11 reference periods, with four passing station checks.
No eligible new Gaia comparison was available. This sample cannot
test the presence of a second astrophysical source.

## Verification

[Enrollment](Enrollment.md) preceded the [frozen design](https://github.com/odcpw/forbit/commit/e15ef1622c0e8ced4559477deb187fec56421f7e),
[input lock](https://github.com/odcpw/forbit/commit/b4ee98e4763d61507aea6ece40d9b9eaa4d80c9b),
[assignment hashes](https://github.com/odcpw/forbit/commit/da83a6d8c5fa827e3a11914961a84efbb3b512a6)
and [prediction seal](https://github.com/odcpw/forbit/commit/e9bb2a8f079d1a06b0b9d09f4588e89c1e7cf9b2).
The operator held the truth key. Both machines agreed on the hashes
before the single reveal. The closest pair among entrants was 61.02
arcseconds apart. The nearest excluded position was 60.11 arcseconds
away. These checks do not prove that nearby stars share no light.

The RTX 3090 station received 5,708 inputs in 5,784 assigned slots.
It measured 5,648, including the 23 historical references, in
[1,367 seconds](cost.json). This is wall time for the combined
research scorer on prepared data. The new profile is included in
the uncertainty timing. The operator independently reconstructed the
assignments, selected periods, endpoint tests, review queues and paired
decisions. Public records omit identifiers, absolute clocks and flux.

From this directory run the following with the [pinned dependencies](../joint17/lock.json).

```sh
python -BI replay.py | cmp - report.json
```

This checks the [anonymous rows](votes.jsonl) against the
[join](join.json) and recomputes the [report](report.json).
A full measurement replication requires separate operator inputs.
In an independent checkout use the enrollment steps, then
`protocol.py freeze WORK`, `protocol.py prepare WORK` and
`forecast.py PACKET INSTALL`, publishing each commitment in order.
After publishing the seal, copy the cost file into the study directory
and run `replay.py --reveal WORK` once before recounting.
