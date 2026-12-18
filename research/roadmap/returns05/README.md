# 05 · Can we pick a better time to check a period?

**18 December 2026 · Stop this version.** Changing the timing
rule on the first visit added three catalogue matches and four
disagreements. Choosing another visit then removed one of each.
Together the changes required two extra reviews of unchanged stars
and lost seven correct single-eclipse injections. Only coverage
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

## Could a better visit selector have passed?

**No. Even a selector told the answers could support at most 24
matches. The test needed 26.** We checked every choice possible
using the recorded visits and the five-offset rule. In only 19 of
117 systems could the visit choice change whether the winner was
supported. At least six disagreements would still be supported,
against four with the original procedure. On the single-eclipse
injections the best possible count was 25, below the 31 needed
to retain the original recoveries.

The first two columns below are observations from the pilot. The
last three are [retrospective bounds](ceiling.json). A review slot
here means one supported period. The fixed-capacity calculation is
an additional comparison, separate from the original pilot criteria.

| Sample | Original slots | Original matches | Most matches, no cap | Fewest disagreements | Most matches within original slots |
|---|---:|---:|---:|---:|---:|
| All 117 reference systems | 25 | 21 | 24 | 6 | 19 |
| Main 102 systems | 17 | 14 | 15 | 5 | 12 |
| Single eclipse injected | 41 | 31 | 25 | 6 | 25 |
| Two eclipses injected | 46 | 29 | 32 | 6 | 32 |

Give the selector both later scores and the reference label. It can
use either visit when both are measurable. Otherwise keep the first
result. The five-offset projection and acceptance rule stay fixed.
This deliberately gives more freedom than the actual selector.

Let $M$ count matching winners supported on at least one allowed
visit, $L$ matching winners supported on every allowed visit, and
$F$ disagreements supported on every allowed visit. The selector
can avoid every optional disagreement. Every optional match costs
one more slot. Hence with at most $B$ slots the best attainable count
is $\min(M,B-F)$ when $B\ge L+F$. Below that capacity, no allowed
assignment fits. There is no extra option to discard a mandatory
decision. We also checked the formula by enumerating the attainable
pairs of slot counts and match counts after each host.

Even if the selector could use the original single-offset rule
on the first visit as a third option, the ceiling would be 25
matches without a cap and 23 within the original 25 slots.
These bounds apply only to the recorded choices. They say nothing
about new periods, different acceptance rules or other stars.

## Where do the missing proposals go?

**60 of the 73 misses start with the first four peaks.** The early
box search keeps four separated peaks in its score. It also checks
multiples and fractions of those periods on a fine local grid.
In 60 of 117 real systems, even the complete set of these grids
could not reach within 1% of the reference period. The reference
is an orbit inferred from spectroscopy. A matching eclipse may be
too weak, absent or associated with a different source.

We [replayed the original search](Proposals.md) on every early
input. Each cell counts the stars still containing a match at that
stage, before looking at later observations.

| Stage | All 117 systems | Main 102 | Single eclipse | Two eclipses | Unchanged |
|---|---:|---:|---:|---:|---:|
| Four peaks with all ratio grids | 57 | 42 | 81 | 82 | 25 |
| After removing similar grids | 56 | 41 | 81 | 82 | 25 |
| Best point on each grid | 54 | 39 | 78 | 79 | 19 |
| Successful model fits | 54 | 39 | 78 | 79 | 19 |
| Winner or retained rival | 44 | 30 | 69 | 70 | 2 |
| Winner | 37 | 24 | 59 | 47 | 2 |

Beyond the first 60 misses, one match disappeared when removing
similar grids, two at local optimization and ten when keeping only
two proposals. The rival alone held seven more matches. An observed
disagreement with the winner does not establish the rival.

The last three columns reuse the same 110 stars. We checked the
unchanged curves against the assigned injection periods even though
nothing had been added. This shows how often a period can appear
in a broad search by coincidence.

**The two-eclipse problem is different.** Adding a second eclipse
to the same primary took the winner from 59 matches to 47, while
the number with a match among the final two rose from 69 to 70.
In a paired recount of [the existing votes](votes.json), 18 correct
winners became correct rivals. Five moved the other way. One former
winner disappeared from the pair and two missing periods became
winners. This is a reason to study ambiguity between competing
periods. Some symmetric eclipses are [indistinguishable in principle](../blind/README.md#why-a-strong-score-still-failed).

## Would simply keeping more peaks solve this?

We continued the same peak-spacing rule, without fitting additional
models. We compared the grids with the host's own period and with
each other main-group host's period in turn.

| Peaks | Own period within reach, out of 102 | Expected count with another host's period |
|---|---:|---:|
| 4 | 42 | 18.8 |
| 8 | 54 | 33.4 |
| 16 | 72 | 56.5 |
| 32 | 92 | 81.9 |

The 32-peak grids reach 50 of the 60 periods the four peaks
missed. They also reach 75.9% of the previously missed cross-host
pairings, compared with 83.3% for the real pairings. The cross-host
calculation reuses the same stars and can break correlations with
sampling or stellar properties. It checks how easy it is to cover
a period by chance. It cannot establish physical recovery.

The next experiment should ask whether the data contain a
repeatable signal at the missing reference periods. Use the
known period only as a diagnostic, fit phase on early data
and score the frozen prediction on later exposures against
matched alternate periods. Keep the candidate search blind to
those reference labels. Widening the period list alone would
make coverage easy to improve without earning another review.

The [input commitment](https://github.com/odcpw/forbit/commit/8606005)
preceded the replay. The [trace commitment](https://github.com/odcpw/forbit/commit/4b9b703)
preceded the reference comparison. The [stage counts](path-results.json)
store pairs of own-host hits and total hits across all other-host
pairings. Divide the latter by the group size minus one for the
expected count. All 447 traces matched between machines. A separate
calculation using every local grid point reproduced all nine stages
for all seven groups. These are retrospective results.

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
and linear ephemeris over this interval. The early coverage check above
addresses a different question. Any use of the continuous check for selection requires new data.

## Recount

The public record has [early predictions](https://github.com/odcpw/forbit/commit/9763bad9f6f68f21847b6a1f660af0a1f790d5fa),
[assignments](https://github.com/odcpw/forbit/commit/7603b27498b8434a794e06a7864e4c008f7988f8),
[visit choices](https://github.com/odcpw/forbit/commit/ba04c135fc945039ccf9f3ad324045a136e40b40)
and [scores](https://github.com/odcpw/forbit/commit/d457386a6ba29c43ed5a0774e9e473ae333f2538)
committed in that order. Run from this directory with the research dependencies.

```sh
python -BI report.py | cmp - report.json
python -BI ceiling.py | cmp - ceiling.json
```

This verifies the chain through the anonymous paired records and
regenerates the [counts and verdict](report.json). An independent
operator recount rebuilt all 447 joined cases from the original
assignments and sealed results. Rechecking identities, late products,
interval calculations or the private join requires the operator inputs.
The same operator controlled the observations and scoring.
