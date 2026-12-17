# Does the strongest period deserve the only follow-up?

**17 December 2026. The new rule found 81 faint injections where the
old choice found 50. At equal numbers of reviews, both retained 29.**
All 13 [preregistered checks](Protocol.md) passed. Keep the rule
experimental. The 42 real systems never prompted a switch, so they
cannot show whether a switch would help on real eclipses.

A star with a short, regular eclipse can look convincing at many
multiples of its period. Suppose one eclipse in sixteen is a little
deeper. Folding the observations at every eighth eclipse also shows
dips. Which interval accounts for the *extra* missing light?

The station proposes six periods. The original rule takes the one
with the largest box least squares signal-to-noise ratio. The
[challenger](Methods.md) estimates a shared pattern of shorter
eclipses and compares the deeper ones predicted by each compatible
period. Can any mixture of the other explanations reproduce that
pattern? A switch requires evidence left over after allowing those
rivals, slow depth changes and small timing shifts. [This example](Geometry.md)
shows why comparing rivals one at a time can fail when observations
are missing. Both rules choose one period using early data. Neither
can change its choice after the later observations are checked.

## What improved on fresh observations

We enrolled 384 new Kepler stars. Each contributed seven related
versions with the same observational gaps. All archive products arrived.
Twelve stars failed the minimum data requirements and another two
lacked search support. All 384 count in recovery rates.

Both rules use the [same final measurement](../joint17/). A correct
faint recovery requires the right long period and phase, the exact
shorter period, an extra-depth call and passage of the station's
early and late checks. The additional dip has one tenth the depth
of the shorter eclipse. The signals are simulated in real photometry.

| Stage on the faint version | Highest peak | Competing periods |
|---|---:|---:|
| Search completed | 370 | 370 |
| At least one of six refined periods matches | 227 | 227 |
| At least one also predicts the correct phase | 135 | 135 |
| Chosen period matches | 95 | 134 |
| Chosen period and phase match | 74 | 116 |
| Correct clock passes station checks | 61 | 98 |
| Also recovers the shorter clock and extra dip | **50** | **81** |

The two rows about the available six are opportunity counts. Among
the 135 cases with an available matching clock, 124 had such a clock
eligible for direct comparison. The selector switched on 53 faint
cases. **All 31 gains** replaced a different integer multiple of the
shorter period. It lost no correct faint recovery. Even a perfect
choice among these six could not fix the 235 completed searches
where no proposal matched both period and phase.

Recovery rose from 13.0% to 21.1%, a gain of 8.07 percentage points
or 62% relative. The one-sided 97.5% lower bound on the mean gain is
4.68 points under the [independent intervention assumptions](Protocol.md#statistical-guarantees-and-their-limits).
The paired evidence product was 287,627 against a threshold of 40.
The sign check gave $2^{-31}$. These concern the specified intervention
on these stars. Neither measures the probability of a planet.

| Ratio of long to short period | Hosts | Highest peak | Competing periods |
|---|---:|---:|---:|
| 2–4 | 96 | 31 | 35 |
| 5–15 | 96 | 16 | 30 |
| 16–32 | 96 | 2 | 12 |
| 33–64 | 96 | 1 | 4 |

The fixed-timing half rose from 27 to 44 and the varying-timing
half from 23 to 37. These are breakdowns of the same trial.

### What else changed?

* Correct stronger additions rose from 235 to 248. Both rules kept
  the same 239 accepted isolated long clocks.
* The same two hosts produced extra calls on pure or varying controls
  under both rules. This reached the permitted maximum of two.
  Both had 370 hosts with searches on both controls.
* Both issued 3 extra calls on isolated long trains, 5 on untouched
  photometry and 5 on displaced pairs. The latter two sets have no
  unambiguous extra-depth truth. The controls do not establish the
  false-alarm rate of the astronomical survey.

## Where the benefit stopped

Each of seven simulated review rounds contained one observation track
per star. A star never competes against its own variants within a round.
The same review capacity does not guarantee the same number of occupied
slots. Count a wrong period, wrong divisor or a call on a labelled
negative as off-target. Untouched and displaced tracks can consume
remaining slots.

| Budget | Method | Used | Correct faint | Correct strong | Off-target | Ambiguous |
|---|---|---:|---:|---:|---:|---:|
| 40 per round | Highest peak | 275 | 29 | 229 | 10 | 7 |
| 40 per round | Competing | 280 | 33 | 234 | 10 | 3 |
| Matched volume | Highest peak | 275 | 29 | 229 | 10 | 7 |
| Matched volume | Competing | 275 | 29 | 234 | 9 | 3 |
| 32 per round | Highest peak | 224 | 9 | 208 | 5 | 2 |
| 32 per round | Competing | 224 | 5 | 214 | 4 | 1 |

At the primary cap of 40, the new list gained 12 correct faint cases
and displaced eight. The ten off-target slots came from just three
backgrounds under each rule. Repeated versions are correlated.

**Matched volume is an exploratory check after reveal.** In each round
we truncated both lists to the smaller number actually filled at 40.
Ten faint cases entered and ten left. The row at 32 was a prespecified
stress test. At that cap the new ranking retained more strong additions
and fewer faint ones. Neither result changes the original decision.
The next useful comparison should measure faint recovery with the same
number of occupied slots on a new sample. No ranking was adjusted here.

## What happened on real stars?

The [reference panel](References.md) has one assigned period per host.
All 42 inputs reached search. Both rules made the same choices.

| Reference | Stars | Period among six | Selected | Selected and accepted |
|---|---:|---:|---:|---:|
| Fresh Gaia spectroscopic orbit | 7 | 2 | 1 | 0 |
| Previously screened planets with RV flag | 11 | 7 | 4 | 4 |
| Previously screened planets with timing flag only | 24 | 15 | 12 | 8 |

Preservation was untested on the Gaia group because the baseline had no
accepted match. A spectroscopic orbit need not eclipse. The known
planet systems are historical controls and five have another confirmed
planet in range. Selecting a different real period can be reasonable.
None of these results is a new object identification.

## Cost and reproducibility

The 3090 station ran 2,632 full searches covering 37,957,720 grid
period evaluations in 283 seconds of scoring, excluding downloads and
transfer. This is elapsed time for the paired replay, including reuse
of identical choices. The two policies shared the CUDA grid and six
refinements. The additional comparison cost a median 16.3 ms of CPU
time per searched track. It switched 90 times across the seven
versions and references. [Measured timings](cost.json) include worker
totals which can overlap. This comparison fixes search opportunities
and caps rather than wall time.

The [post-reveal audit](audit.py) replays both choices directly from
the six anonymous BLS and comparison [scores](scores.jsonl), in
zero-based tie order. It also checks the matched-volume result.
Run `python -BI audit.py` in this directory. The operator generated
the public score pairs with `audit.py --extract FORECAST_FILE`, which
checks the full private forecast digest first. Null rows identify
unsearched tracks. The public values cannot establish the provenance
of the input fluxes on their own.

## What a reader can check

We used the [retired 384-star cohort](../joint17/) for method development
only. The baseline got 46 faint signals there and the chosen rule got 87.
Those counts contributed nothing to the new decision.

The [new roster](https://github.com/odcpw/forbit/commit/4db0aef08f9d73ad9a27654083fea41b5cda1be0)
and [real reference panel](https://github.com/odcpw/forbit/commit/0308ede67d4ba94db6e3098e9dffd66958c465f1)
were committed before their respective downloads. The
[selection and scoring code](https://github.com/odcpw/forbit/commit/bfe28e9c5f7acfdaf3f1c8cde46971b1eb66a218)
was public during acquisition. The [lock](lock.json) binds code and
input receipts before injection. We ran the experiment on a GeForce
RTX 3090 with two scoring processes and the existing station GPU lock.
The [forecast commitments](https://github.com/odcpw/forbit/commit/b3677fa2974f4ebecd75709efce56b9a0b042aff)
were pushed before joining the answer key.

Recompute the public [report](report.json) from the [anonymous
decisions](votes.jsonl) with NumPy, SciPy and Astropy, from this
directory in a complete checkout.

```sh
python -BI evaluate.py | cmp - report.json
python -BI evidence.py
```

One main row holds all seven versions of one background. `pick` gives
the two zero-based indices in proposal order, first the BLS winner,
then the competing rule's choice. `period` and `clock` list the refined
indices that matched in period and in period plus phase respectively.
`eligible` contains the indices with comparison scores. `checks` stores
the result for each distinct winner, with the review margin for eligible
extra calls. `tie` gives the ordering of the random tokens without
releasing the tokens themselves. A track with no choice records whether
input was available. Each reference row has a catalogue group and one
track. The two decision policies share the same input for every track.

The recount verifies the arithmetic given those calls. It cannot
independently verify measurements against the underlying photometry.
The operator holds the keyed manifests, coordinates, original inputs
and complete predictions. The transfer included only the five
observation arrays and the commitments needed to score them. This
was procedural blinding. Tracks can share recognizable timestamps.

For an independent replication, use a new study directory and fresh
commitments. Preserve all existing commitments and results.

1. Follow [enrollment](Enrollment.md) and the [reference recipe](References.md).
   Use the previous study's `enroll.py snapshot DATABASE` with the
   station read-only. Update the exclusion set and sky coordinates
   for every subsequent cohort. Run `roster.py freeze WORK` and
   publish the enrollment, then `roster.py acquire WORK`.
2. Publish the protocol and code before building the interventions.
   Once both acquisitions finish, run `freeze.py WORK`, commit its lock
   and run `package.py WORK`. The original trial used the exact
   [deployment and dependency hashes](../joint17/lock.json).
3. On the scoring host with the matching checkout and station, run
   `search.py PACKET INSTALL` on a copy of the anonymous packet.
   Publish the returned digest set as `seal.json` before reveal.
4. Return `forecasts.json` and `cost.json` to the operator's working
   directory. Run `evaluate.py --reveal WORK` once to write the votes
   and print the tally. Subsequent recounts omit the reveal flag.
