# What else could explain a deeper eclipse?

**17 December 2026 · Failed the ordinary control requirement.**
The three checks cut the number of ordinary control stars flagged
for an extra dip from **five to three**. The [limit was two](Protocol.md).
They preserved all 404 correct simulated recoveries from the expanded
search and caught most deliberately difficult alternatives. The live
survey and its review rules stay unchanged.

Imagine a star that dims every ten days, with an unusually deep dip
every 70 days. A second star dimming every 14 days would put its dips
on top of the first star's every 70 days. It should also dim separately
on days 14, 28, 42 and 56. Look for those dips before proposing a third
source.

We tested [three explanations](Methods.md) on a fresh draw of 384
Kepler stars. Each check can hold an apparent extra signal for study.
None changes a period or removes a star from the survey.

* **[Two short periods](Short.md)** looks for distinct events between
  the coincidences and requires the early prediction to repeat later.
* **[Alternating depths](Parity.md)** asks whether primary and secondary
  eclipses of a binary explain the pattern. It abstains if every second
  dip is an anchor and the depths cannot distinguish the explanations.
* **[Stellar variability](Background.md)** estimates oscillations outside
  eclipse windows and measures how much apparent excess they explain.

## The ordinary safety check

The same five stars produced extra calls on the constant or varying
short-train controls before the checks. Two were fully resolved.
The three that survived still count, even though none made the top
40 reviews in its round.

Three failures in 384 is 0.78% observed. The chance of three or fewer
at the prespecified 2% boundary is about 5.09% under a common binomial
risk. This is too high for the planned 2.5% evidence level. The
[original safety criterion](../lattice/Methods.md#evidence-before-the-queue)
stands. **25 of 26 checks passed**. All are required.

[Tracing the three failures](Residuals.md) found two in which the
original photometry supplied most of the apparent excess. In the
third, a small period error accumulated to nearly half an hour.
Supplying the true simulated clock reduced the later excess from
693 to 148 parts per million. These are post-reveal observations.

## Where the checks worked

Each background also received three deliberately difficult versions.
Each has an explanation for a deeper dip without adding a separate
long-period source. These tracks are outside the ordinary safety test
and review queues.

| Simulated alternative | Searched | Extra calls before checks | Remaining |
|---|---:|---:|---:|
| Alternating primary and secondary eclipses | 376 | 228 | 37 |
| Two overlapping shorter periods | 376 | 237 | 3 |
| A coherent brightness oscillation | 376 | 188 | 0 |
| **Total tracks** | **1,128** | **653** | **40** |

The checks held 613 of 653 calls. Counting **stars** instead of tracks,
312 stars triggered on one or more alternatives. All offending calls
were held on 272 of them, or 87.2%. The prespecified log evidence
product was 82.56 against a threshold of $\log 40$. This addresses
the [constructed alternatives](Methods.md#what-counts-as-a-solved-case)
only. The alternative cases were chosen to challenge these methods
and are much more specific than natural variability.

The tests overlap. The short-period check alone completely cleared
65 hosts, parity alone 19 and background alone 23. Short-period and
parity checks together cleared 203. Adding the background check
cleared another 69. Averaging over all six orders of addition assigns
131.7, 98.7 and 41.7 of the 272 clearances to the three checks,
respectively, rounded. On 33 of the 37 surviving alternating cases,
the method found the alternation but also found residual support for
extra depth and deliberately kept the call.

## Recovery and equal review effort

These are [simulated additions](../joint17/Protocol.md#scene-construction)
in real photometry. Each star contributes separate faint and strong
versions. The long period, phase, shorter divisor and extra-depth
decision must all be correct and the station checks must pass.

| Before review | Six periods | Expanded | Expanded with checks |
|---|---:|---:|---:|
| Faint recoveries | 74 | 161 | 161 |
| Strong recoveries | 237 | 243 | 243 |
| Isolated long periods retained | 222 | 222 | 222 |
| Ordinary control stars flagged | 5 | 5 | 3 |

The **period search** contributed all 87 additional faint recoveries.
The new checks preserved them. Of those gains, 47 periods and 39
starting phases were missing from the original six. One correct
clock had been available but unselected. No earlier correct faint
recovery was lost. The pre-review gain was 22.66 percentage points.
Its one-sided 97.5% lower bound was 17.15 points under the [paired
intervention assumptions](../lattice/Methods.md#evidence-before-the-queue).

Every method used 40 slots in each of seven rounds, with a different
version of each host in each round. The [limited swap rule](../lattice/Priority.md)
can replace up to two reviews per round.

| Period choice and checks | Order | Faint | Strong | Total correct | Off target | Unlabelled |
|---|---|---:|---:|---:|---:|---:|
| Six | Margin | 38 | 228 | 266 | 10 | 4 |
| Six | Limited swaps | 43 | 224 | 267 | 10 | 3 |
| Expanded | Margin | 43 | 223 | 266 | 10 | 4 |
| Expanded | Limited swaps | 51 | 217 | 268 | 9 | 3 |
| Expanded with checks | Margin | 54 | 225 | 279 | 1 | 0 |
| Expanded with checks | Limited swaps | **61** | **219** | **280** | **0** | **0** |

At fixed expanded generation and limited swaps, the new checks added
12 correct reviews. Compared with the original six and margin order,
the full pipeline gained 23 faint and displaced nine strong reviews.
Removing one entire host at a time left a net advantage of 7–14
correct reviews over that original comparator. At the lower cap of
32, the corresponding totals were 224 versus 217.

The 280 selected examples came from **225 distinct stars**. Another
134 eligible calls waited outside the checked queue. The artificial
mix contains many more simulated signals than an ordinary survey.
These counts cannot estimate how many real discoveries a reviewer
would see.

## Real binaries and limits

Of [71 fresh real references](Binaries.md), the submitted shorter period
matched two of three Gaia spectroscopic orbits, 35 of 44 Gaia eclipse
periods and 16 of 24 historical Kepler periods. These are period
matches before station flags. Eight historical matches and no Gaia
matches passed the extended checks. The two period policies never
disagreed on a reference. A single historical binary had a surviving
extra-depth call. [Its support weakened on omitting a quarter](Residuals.md#why-the-real-extra-call-stays-internal).
No additional object was verified.

## Verification

All 384 background files and 71 real references arrived. Six
backgrounds lacked usable inputs and two more lacked search support.
All remained in the denominators. The [RTX 3090 run](cost.json)
completed 3,831 searches in 588.5 seconds, including CPU checks.
That covered 55,245,112 period trials and 2,058,980 supported
period-and-phase patterns. This timing excludes archive retrieval,
simulation and transfer.

From this directory in a checkout with the [pinned versions](../joint17/lock.json),
recount the [anonymous votes](votes.jsonl).

```sh
python -BI assess.py | cmp - report.json
```

The [protocol](Protocol.md), [input lock](lock.json),
[assignment digest](receipt.json) and [sealed predictions](seal.json)
preceded the [answer join](join.json). The public recount verifies
the commitments to the anonymous decisions and recalculates the
[report](report.json). The operator separately checked every packet
digest, the intervention draws, phase comparisons, all 84 review
selections and all seven subsets of the three tests. The original
identities, keyed assignments, observations and full predictions
remain private. A public recount cannot authenticate the private
photometry or establish that the operator stayed blind.

To replicate on new observations, use a separate study directory
and fresh [enrollment](Enrollment.md). Run `draw.py` and `binaries.py`
with `freeze` before `acquire` on their respective work directories.
Publish each commitment in advance. Run `bind.py freeze WORK` and
publish the lock before `bind.py prepare WORK`. Publish the packet
receipt. Score an anonymous copy with `score_rivals.py PACKET INSTALL`.
Publish its digest set, verify the returned files and place `cost.json`
beside the analysis. Use `assess.py --reveal WORK` once and save the
output. The optional `diagnosis.py WORK` is for post-reveal study.
