# 05 and 17 · Can we find missing periods and improve the review list?

**One fresh test, 17 December 2026.** The previous
[comparison](../competing/) left 235 of 370 searched faint cases
without a correct period and phase among the six proposals. At the
same number of occupied review slots the two methods retained the
same number of faint signals. Test both problems together, measuring
the separate contribution of each change.

All previous samples are development data. On the last 384 hosts,
the expanded search gave 174 correct faint recoveries versus 81.
An unrestricted review order combined with that search displaced 72
strong recoveries at 280 occupied slots. That led us to limit changes
to the review list. No development case counts toward validation.

## Cohort and blinding

* Use the [384 newly drawn backgrounds](Enrollment.md), including misses.
  [Scene construction](../joint17/Protocol.md#scene-construction) and
  [injection code](../joint17/inject.py) stay frozen. Periods are
  uniform from 61 to 100 days. We test a specific family of nearly
  coincident dips against a broader 60–300 day search. This experiment
  says little about arbitrary second planets.
* Use the same seven tracks per host in this order. Original photometry,
  short train alone, coincident 10% addition, coincident 50% addition,
  varying short train, isolated long train and displaced pair. Cover
  ratios 2–4, 5–15, 16–32 and 33–64 with both fixed and varying timing.
  Each of eight strata has 48 stars.
* Separately test [80 known binaries](Physical.md) using one previously
  committed reference period per star. Keep the Gaia velocity, Gaia
  eclipse and historical Kepler results separate. Those 80 contribute
  no simulated targets, queue entries or trials to the primary analysis.
* Publish both enrollment commitments before retrieving their respective
  inputs. Check availability and integrity only. Commit the methods,
  code and intake hashes before generating new scenes. Publish the
  anonymous assignment digest before scoring. Mix the resulting 2,768
  slots by opaque token. Send only time, PSF flux and error, aperture
  flux and quarter plus receipt and checksums to the scoring host.
  No truth labels, clocks or object IDs. Keep empty slots.
* Process one track at a time within each worker. No comparison across
  inputs. This is procedural blinding. The operator holds the keys and
  timestamps from the same star can be recognizable. Publish the
  complete forecast digests before joining the answer keys. One
  reveal. Retire the cohort on completion, including a failed test.
  Only interrupted runs may resume with identical inputs and code.

## Two choices, one late check each

1. Use the [previous search](../competing/Protocol.md#shared-search-and-independent-choices)
   with its station binaries, input checks and thresholds. Also decline
   a non-increasing time sequence in the positive PSF series before
   either policy runs. One CUDA scan. Refine six peaks with Astropy
   on quarters through 11. Both selectors see only early values.
2. The baseline `cone` is the frozen six-period selector. The
   `expanded` policy may [generate one more clock](Generation.md).
   If it abstains, use the baseline. Fix both decisions before evaluating
   the later quarters. Reuse identical decisions. Require the same
   [extended checks](Methods.md) and [two-block fit](../joint17/Methods.md)
   on that one clock. No fallback if the later observations disagree.
3. Count a correct faint or strong recovery using the [locked
   definition](../competing/Protocol.md#counting-success). Require
   period error at most 0.02%, first and last nominal centers within
   half the injected short duration, no extended flags, recovery of the
   correct divisor, evidence of the short train and an extra-depth call.
   Record new-only successes according to whether the six lacked the
   period, lacked the phase, or already included a correct clock.
4. A pure or variable control is harmed by an extra call on **any**
   accepted clock. Count the union once per host, even if only one
   version was searchable. For isolated long signals, count a correct
   accepted clock alone as recovery. Record extra calls separately.

## Equal numbers of occupied slots

Use the same [keyed rotation](../competing/Protocol.md#fixed-review-budget)
for all four combinations of selector and order. Each round has one
version of each host. Over seven rounds each host appears once in
each role. Sort only accepted extra calls. In every round take

$$
k=\min(40,\ \#\text{eligible cone},\ \#\text{eligible expanded})
$$

for **each** combination. Record waiting counts separately. Cross the
two selectors with the old margin and [constrained review value](Priority.md).
Priority may replace at most $\lfloor k/20\rfloor$ members of the
same selector's margin set. Ties follow anonymous token rank.
Compare expanded plus constrained priority with cone plus margin.
Also isolate the priority change by holding expanded generation fixed.

A correct faint or strong signal gets its respective credit. An
untouched or displaced case is unlabelled and consumes a slot. All
other reviews count as off target. Report all four cells, distinct
hosts, [effect decomposition and whole-host deletion](Methods.md).
Repeat at cap 32. Show unrestricted priority at both caps. The lower
cap, deletion analysis, unrestricted ordering and strata are descriptive.
No alternative can replace a failed primary comparison.

## Requirements fixed before scoring

All rows must pass. The earlier [paired tests](../competing/Protocol.md#statistical-guarantees-and-their-limits)
and their numeric limits are unchanged. See [Methods](Methods.md) for
the unit of inference, assumptions and limitations.

| Requirement | Limit |
|---|---:|
| Net correct faint gains before the queue | ≥20 of 384 |
| Evidence product for positive mean gain | ≥40 |
| One-sided sign tail | ≤0.025 |
| New-only correct faint recoveries missing a clock among six | ≥20 |
| Hosts searched on both pure and variable controls | ≥359 |
| Hosts harmed by expanded on either control | ≤2 |
| Correct accepted baseline isolated long clocks | ≥202 |
| Previously correct isolated clocks lost | ≤4 |
| Extra calls on isolated long trains | No increase |
| Correct strong signals before the queue | No decrease |
| Faint signals retained in the primary queue | Strict increase |
| Strong signals retained in that queue | ≥90% of baseline count |
| Combined correct signals retained | No decrease |
| Off-target reviews | No increase |
| Priority alone on expanded, faint retained | Strict increase |
| Priority alone on expanded, combined correct | No decrease |
| Priority alone on expanded, off target | No increase |
| Previously exact short-period reference matches lost | Zero |
| Previously exact and accepted reference matches lost | Zero |

This is a **research comparison**. The two preservation checks can
pass with no real switches. Report how many independent short-period
outcomes differed and whether a direction was observed.
Zero disagreements supply no positive evidence for real improvements.
A real binary period cannot verify the simulated extra source. Even
passing every check leaves both changes experimental pending fresh
independent validation of the physical signal and workload. No
production changes, automated rejection, discovery claim or outreach.
