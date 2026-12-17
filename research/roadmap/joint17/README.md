# Can a weak dip hide inside a stronger one?

**17 December 2026 · The joint fit passed the conditional test. Keep it experimental.**
Given the long period and epoch, the fit recovered 263 of 384 paired
signals. When it had to rely on the station's long-period search, it
found the correct extra dip on **46 of 384** faint injections. The
difference is the main finding for the observatory. Getting the right
period and phase to the measurement matters more than the conditional
score suggests.

Think of a star that dims every five days. Every sixteenth dip is a
little deeper. If we know to check the 80-day interval, we can compare
those dips with the fifteen in between. When we have to discover that
interval, many other multiples of five days can also look convincing.

## 05 · What the light curve can distinguish

The [joint fit](Methods.md) first learns the shorter period and shape
from intervening early dips. It allows a local baseline, timing shifts
and slowly changing eclipse depths. Then it measures only the part of
the extra dip that those effects cannot reproduce. It repeats the
measurement on later quarters with the shorter period and shape fixed.
A separate bound limits the apparent extra depth from finite timing
shifts for fixed templates, masks, weights and fitted short depths.

For identical shapes and a constant shorter depth, let $u$ be the
weighted energy of the template at the proposed long times and $v$ the
energy between them. The information left for the extra depth is
$uv/(u+v)$. If there are no intervening observations, even flawless
photometry at the long times cannot distinguish the two depths.
Allowing arbitrary depth at every short eclipse creates the same
ambiguity. The solution depends on the physical restrictions we impose.

### The locked comparison

A pair succeeds only if both versions identify the correct shorter
period, the 10% addition triggers an extra-depth call and its pure
partner does not. The two methods independently inferred the hidden
integer multiplier. All counts use 384 hosts, including missing cases.

| Given the proposed long clock | Earlier rule | Joint fit |
|---|---:|---:|
| Measurable on both versions | 343 | 374 |
| Correct pairs with a 10% addition | 7 | **263** |
| Correct pairs with a 50% addition | 276 | 344 |
| Extra calls on pure short trains | 0 | 0 |
| Extra calls on short trains with 8% depth modulation | 0 | 0 |

All [five criteria](Protocol.md) passed. Support exceeded 288, recovery
exceeded 93 and the pure count was below the cap of seven. There were
256 joint-only successes, zero earlier-only, seven shared and 121 neither.
The one-sided paired sign tail is $2^{-256}$. The fixed product for
heterogeneous hosts is $1.5^{256}$, above 40. The gain was 66.7 percentage
points with a one-sided 97.5% lower bound of 59.6 points under the
protocol's independence assumptions. This is uncertainty about these
simulated scenes on the selected backgrounds. Shared systematics and
real blends can behave differently.

| Multiplier | 10% recovery with fixed times | With timing variations | Correct faint signal after search and checks |
|---|---:|---:|---:|
| 2–4 | 30/48 | 33/48 | 29/96 |
| 5–15 | 35/48 | 39/48 | 11/96 |
| 16–32 | 32/48 | 30/48 | 4/96 |
| 33–64 | 32/48 | 32/48 | 2/96 |

The two timing columns are conditional paired recoveries. The last
column counts the individual faint version and is descriptive.

### How much did the earlier rule's tolerance matter?

**Exploratory, after opening the key.** The [earlier rule](../harmonic/diagnostic.py)
was designed to recognize similar depths. When both observing windows
establish equivalence within ±25%, it calls a repeat before considering
excess. A 10% addition falls inside that tolerance. Comparing seven with
263 therefore changes both the measurement and the question asked of it.

We reproduced the earlier calls from the sealed tracks, then recomputed
them without giving equivalence priority. We also tried the joint fit's
two score thresholds on the older depth differences. Both comparisons
keep the old choice of shorter period, data requirements and short-signal
checks. Neither uses the joint fit's bound on timing shifts.

| Method | Conditional pairs | Conditional pure calls | Correct individual faint after search | Pure calls after search |
|---|---:|---:|---:|---:|
| Earlier, frozen | 7 | 0 | 2 | 1 |
| Earlier, skip equivalence and require both scores ≥3 | 65 | 0 | 3 | 2 |
| Earlier, skip equivalence and use the two new score cuts | 118 | 1 | 13 | 6 |
| Joint fit, frozen | 263 | 0 | 46 | 1 |

The tolerance explains part of the difference. The comparison cannot
isolate every component or establish superiority at a matched false-alarm
rate. It changes no decision. Run `python -BI comparison.py` to recount
the [two additional decisions](comparison.json) per eligible track.
For the underlying [calculation](comparison.py), use
`comparison.py --score PACKET` on the scoring host with its sealed
forecasts. Save that output privately and use
`comparison.py --align WORK SCORES` on the operator host to reproduce
the anonymous decisions in a clean results directory. The first
exploratory run stopped while serializing a NumPy boolean. We converted
it to a Python boolean and reran that comparison. The sealed forecasts
were unchanged.

## 17 · What reached the fit in a real search?

We replayed the station's 60–300 day search on all seven versions.
Of 2,688 planned tracks, 2,653 had usable inputs and 2,646 met the
branch requirements. Those searches tested 38,155,662 grid periods
in total. The [station flags](../../../station/screen.py) include
early and late event checks. Here “accepted” means no such flag, before
catalogue checks, source attribution or human review.

| Faint injection, one per star | Hosts |
|---|---:|
| Enrolled | 384 |
| Search ran | 378 |
| One of six candidate periods within 0.02% of the injected long period | 218 |
| Refined winner within 0.02% | 86 |
| Winner also predicts both ends of the time span within half a dip width | 69 |
| Matching clock passes station flags | 57 |
| Joint fit also gets the shorter period and extra dip right | **46** |
| Earlier rule gets them right on the same accepted search | **2** |

These observed counts are nested here. The refinement can in principle
move a peak into tolerance. In 231 faint cases the winner was a different
integer multiple of the shorter period within the same tolerance.

The strict **paired** outcome after search was 14 for the joint fit and
zero for the earlier rule. For all 32 remaining correct individual
recoveries, the pure partner failed to select the designated long clock.
A pure short train has no special extra dip to distinguish that multiple.
The strict pair measures availability of both versions, while individual
recovery measures what one search on a faint injection could find.

The joint fit made 47 extra calls on accepted faint cases. One was at
a wrong clock. The same anonymous background also produced the one
accepted extra call on pure short trains and the one on variable trains.
There were no extra calls among the three unmodified tracks that passed
the search flags. This small set cannot calibrate the survey's false-alarm
rate. The seven versions share noise and must never be counted as
independent stars.

**Decision.** Retire this sample from validation. Leave the broad search,
rankings, rejection rules and specialist review unchanged. The next
useful test would keep several competing clocks long enough to compare
their intervening eclipses. Compare against one winner at equal review
budget on fresh data, with independent physical labels and an explicit
alarm ceiling. An assignment of extra light loss alone cannot distinguish
a planet from a blended binary or a varying eclipse.

## What was blind

We froze [the roster commitment](https://github.com/odcpw/forbit/commit/7416ffd8d5989717a5ee90dfa5e02735c25b2728)
before retrieval and [the full protocol and code](https://github.com/odcpw/forbit/commit/c80e858a86601db88be426c87e66489af62b98f6)
before making the test signals. The [earlier 128 stars](../harmonic/)
were development data. Of 9,499 eligible Kepler positions we selected 384.
Each was more than 60 arcseconds from the others and from recorded exclusion
positions at enrollment. Every input passed archive identity and checksum
checks. Five failed the minimum data requirements. They remain misses.

For each star we used the same observations seven ways. The two main
versions differed only by a simulated dip one tenth as deep as the shorter
eclipse, recurring at every nth eclipse. We kept real gaps and used
two timing regimes, four ranges of n and 48 hosts per combination.
A [physical simulation](inject.py) integrates limb-darkened disks over
each exposure. It models additive losses on separate light sources in
already flattened photometry. This is a test of blended signals. The
injections cannot establish the identity or orbit of a physical companion.

The RTX 3090 station received anonymous arrays and an imperfect duration
along with the nominal period and epoch. The conditional fit used this
clock. The long-period search received only the observations. Each
worker scored one track at a time with the original station GPU lock.
The operator retained the key on a separate computer. These are procedural
safeguards. Identical time grids could let someone link related inputs.
We [published the forecast hashes](https://github.com/odcpw/forbit/commit/71f57f16493b1598c81ef291ed745079f582b3bb)
before joining the predictions to the key.

## Recount and replay

From this directory in the repository with NumPy, SciPy and Astropy,
recompute the [report](report.json) from the [anonymous calls](votes.json).
The three entries per method are proposed divisor, short evidence and
extra-depth decision. A null entry means no measurement. The separate
[power calculation](power.py) uses an illustrative planning distribution.

```sh
python -BI judge.py | cmp - report.json
python -BI power.py
```

The public calls reproduce the counts. Full measurement replay also
requires the operator's original roster, key, data and the
[locked environment](lock.json). The versions and hashes cover the
comparator, analysis and installed station dependencies. For an independent
replication use a new directory and a separate checkout with new
commitments. Never overwrite a completed study.

1. Take the read-only station snapshot with `enroll.py snapshot DATABASE`
   and save its output to `snapshot.json`. Supply the [prior exclusions](Enrollment.md)
   as KIC strings in `exclude.json` and additional sky pairs in degrees
   in `fields.json`. Run `enroll.py freeze WORK`, publish the commitment,
   then run `enroll.py acquire WORK`.
2. Save `integrity.py station INSTALL` output as the station manifest.
   Run `integrity.py freeze MANIFEST` with the matching environment and
   publish the lock. Run `inject.py WORK` only after that freeze.
3. Send only `WORK/packet` to the scoring host. With the frozen checkout
   and installed station run `measure.py PACKET INSTALL`. Publish its
   returned digest pair as `seal.json`. Copy the sealed predictions to
   `WORK/predictions.json` and run `judge.py --reveal WORK` once to
   produce the votes and print the tally.
