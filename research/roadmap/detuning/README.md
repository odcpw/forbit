# 05 and 17 · When two eclipses drift past each other

**18 December 2026 UTC. Keep the previous method.** The challenger
passed the original 26 conditions and five of the seven new ones.
It lost two correctly recovered signals and caught no additional
false calls in the new overlap test. The live survey and manual review
rules are unchanged. These are tests with injected signals, not discoveries.

Two short cycles can line up every few months. The extra loss of light
can look like a third object. We tried predicting one train from events
outside the other and asking how much of that apparent third signal
it explained. We also [fit timing and depth together](Coupled.md) to
reconsider marginal cases and [tested how much information survives
a 2:1 period ambiguity](Ratio.md).

## What did the new checks change?

We used 384 [fresh Kepler backgrounds](Enrollment.md). The two versions
saw identical measurements and proposed the same periods. Only the
decisions to keep or withhold extra signals could change.

| Outcome on the same stars | [Previous six checks](../uncertainty/) | Challenger |
|---|---:|---:|
| Faint additions recovered | 169 | 169 |
| Strong additions recovered | 252 | 252 |
| Isolated long periods recovered | 236 | 236 |
| Ordinary control stars flagged | 0 | 0 |
| Stars flagged in the three previous stress tests | 2 | 1 |
| False calls in the new drifting pair | 2 | 2 |
| Correct recoveries with a third pulse in that pair | 215 | 213 |
| Correct reviews at 40 per rotation | 280 | 280 |

The original six-period search recovered 99 faint and 249 strong
additions. The gain to 169 and 252 came from earlier work. Neither
new method changed a single occupied slot at 40 or 32 per rotation.
The 280 reviews spanned 235 stars and seven simulated rotations.
One additional old stress case was caught on the overlap version of
row 154. A wave on row 304 still triggered.

### A test with little room to improve

The [drifting pair](Interventions.md) adds two eclipses with
different widths and slightly mismatched periods. A second version
on the same star adds a genuine third pulse at 20–50% of the broad
eclipse depth. Both versions were searchable on 372 stars.

The expanded search issued 131 extra calls in the negative version.
The [drift check](Slip.md) flagged 111. **All 111 were already withheld.**
The previous method left just two errors. Even correcting both with
no losses could have produced an evidence product of at most
$1.5^2=2.25$. Reaching the frozen threshold of 40 requires at least
ten clean wins. This sample could not establish the intended benefit.

In fact, there were zero wins and two losses. The product was 0.25,
with a conservative [95% interval](../uncertainty/Increment.md) for mean
net benefit of −2.10 to +1.09 percentage points per enrolled star.
Both the evidence and the zero-loss requirements failed. The interval
allows small improvements and small harms. The experiment does not
determine how often such overlaps occur in the sky.

### Is the hard part finding the period or recognizing the shape?

With two eclipses per long cycle, a deeper event on every second pass
can be a single binary. If the two losses have the same center, their
sum still looks like a single symmetric pulse. The [shape calculation](Ratio.md)
derives a range of offsets invisible even with noiseless samples.
For two equal-shape smooth pulses, the information separating them
from a re-centered single pulse is at most proportional to the fourth
power of their separation under the stated noise model.

We compared coincident eclipses with a visibly displaced second dip
(a shoulder). A flag means a single symmetric profile failed repeatedly
in both time blocks. It cannot identify the source.

| Shape diagnostic | Coincident | Displaced |
|---|---:|---:|
| Supplied period, phase and width after reveal | 1 of 366 covered | 160 of 366 covered |
| Blind extra calls reaching the 2:1 test | 283 | 134 |
| Of those, on the assigned period, phase and divisor | 283 | 32 |
| Blind flags on that assignment | 0 | 17 |

Of the 160 supplied-clock flags on displaced dips, 88 lacked a matching
blind clock, 53 had one but never reached the extra-call test, and
three reached it without a flag. Sixteen survived both paths. One
additional blind flag appeared only at the fitted geometry.
This breakdown is descriptive. The supplied-clock check bypasses
selection and has no vote.

Among correctly recovered 2:1 additions before holds, the joint
timing and depth fit supported 9 of 13 faint and 14 of 19 strong cases.
The shape test resolved none. The joint fit released just one otherwise
held call across the trial, a displaced dip on row 182 at a mismatched
clock. A well measured depth difference still leaves the cause open.

## What the missed cases tell us

After the reveal we used the hidden simulation to subtract the exact
narrow eclipse. We kept the original scale, fitted pulse shape and noise
floor, and refit the same baseline and weights. The table shows **residual
support** under the [original subtraction rule](Slip.md), without
rerunning selection. The row numbers are zero-based anonymous assignments.

| Row and planted addition | Exact subtraction at selected clock | Also supply period, phase and divisor | Also supply broad width | Same geometry on flat background |
|---|---|---|---|---|
| 134 · none | Yes | No | No | No |
| 304 · none | Yes | No | No | No |
| 203 · 40.7% | No | No | No | Yes |
| 217 · 25.2% | No | No | Yes | Yes |

Exact subtraction alone left all four cases on the wrong side of
the residual test. On 304 the fitted divisor itself differed.
On 203, even with the true clock and width, the late score was 0.67.
It reached 18.21 after replacing the real light curve with a flat
background at the same sample times. This also removes observational
noise. It cannot tell us which part of that background mattered.
The single coincident shape flag, row 368, had four early and three
late quarters with contradictions. The untouched background had as
many, plus contradictions on the opposite events in both blocks.

These [labelled replays](residuals.json) suggest testing a fit that
allows several plausible periods, widths and backgrounds together.
A future comparison should plan for the number of *remaining* errors
and retain a separate representative sample for safety. This cohort
is retired. None of these replays changes the score.

## What can be verified?

All 384 files arrived. Seven failed input checks, then five more
lacked search support. We counted all 384 throughout. Of the 24 real
Kepler binaries both searches matched 14 catalogue periods, five
after acceptance. No period switched. No unused Gaia comparison
qualified. The reference panel cannot verify an additional source.

The [3090 run](cost.json) measured 5,232 of 5,400 slots with 5,302
inputs. It evaluated 75,452,066 period trials in 850.5 seconds using
two workers and CPU verification. This excludes acquisition, simulation,
transfer and two interrupted attempts.

* We published [the protocol](Protocol.md), [input lock](lock.json)
  and [assignment hashes](receipt.json) before scoring.
* The first attempt hit an empty-array exception. The [pre-reveal
  guard](Restart.md) handles zero events as insufficient support.
  **This deviated from the identical-code restart clause.** It reproduced
  all 150 retired predictions in the station check. The SSH connection
  ended during the next attempt. Neither attempt saved predictions.
  The full run then completed independently of the connection using
  the same guarded code and packet.
* [Prediction hashes](https://github.com/odcpw/forbit/commit/cdb756c0287e40d1776d02f935437081ef0bbdbf)
  were public before the [single label join](join.json). The operator
  held the key. Identical timestamps could link versions.
  The public record verifies the anonymous forecasts and arithmetic.
  Authenticating the observations and labels requires the private archive.
* A separate operator audit reproduced both review schedules, phase
  matches, interventions, hold subsets and packet digests. The closest
  pair of entrants was 80.63 arcseconds apart. The nearest excluded
  position was 60.03 arcseconds away.

From this directory with the [pinned dependencies](../joint17/lock.json),
verify the [restart commitment](restart.json), [anonymous rows](votes.jsonl)
and [report](report.json).

```sh
python -BI -c 'import sys; sys.path.insert(0, "."); import restart; restart.verify()'
python -BI results.py | cmp - report.json
```

For an operator replay follow [enrollment](Enrollment.md), then use
`trial.py freeze WORK` and `trial.py prepare WORK` with the separate
commitments above. The completed scorer was `restart.py PACKET INSTALL`.
After publishing its digests, return the forecasts and cost file,
copy the latter here and run `results.py --reveal WORK` once in a
checkout at the seal. With the join in place, `residuals.py WORK`
replays the [post-reveal diagnostics](residuals.py).
