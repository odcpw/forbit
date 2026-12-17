# Can we recover a period missing from the six best peaks?

**17 December 2026 · More faint signals recovered, safety test failed.**
On 384 fresh Kepler backgrounds we recovered **160** simulated faint
signals versus **89** using the [six-period rule](../competing/).
At 280 occupied review slots the combined changes retained **48**
faint signals versus **31**. Both searches made extra calls on the
same five control stars. The limit was two. Neither change enters the
live survey.

Suppose a star dims every five days. Every sixteenth dip is slightly
deeper. A search can find a strong 80-day period and still miss the
deeper dips by starting on the wrong one. The [new method](Generation.md)
tests each starting dip and repeat count allowed by the early data.
It needs evidence that survives removing any one measured event.
Only one choice goes forward to the later observations for each policy.

## What changed on fresh stars?

We [committed the rules](Protocol.md) before creating simulated
signals. Every star contributed seven versions with the same gaps.
Three backgrounds failed input requirements and another four lacked
search support. All 384 count. A faint addition has one tenth the
depth of the short eclipse. The simulated long period is 61–100 days
within the wider 60–300 day search.

| Stage on the faint version | Six periods | Expanded search |
|---|---:|---:|
| Completed searches | 377 | 377 |
| At least one period within 0.02% | 220 | 274 |
| At least one also matches phase | 148 | 238 |
| Chosen period and phase correct | 130 | 220 |
| Correct and passed station checks | 102 | 175 |
| Also found the right shorter period and extra dip | **89** | **160** |

The new method changed 90 faint choices. Of 71 additional correct
recoveries, the first six proposals missed the period in **45** and
had the period but missed the phase in **26**. No previous correct
faint recovery was lost. Most gains came when many short eclipses
fit in the long interval.

| Short cycles per long interval | Stars | Six periods | Expanded |
|---|---:|---:|---:|
| 2–4 | 96 | 36 | 39 |
| 5–15 | 96 | 34 | 41 |
| 16–32 | 96 | 14 | 37 |
| 33–64 | 96 | 5 | 43 |

The pre-review gain was **18.49 percentage points**. Under the
[paired intervention assumptions](Methods.md#evidence-before-the-queue),
the one-sided 97.5% lower bound is 13.51 points. The evidence product
was $1.5^{71}$ against a threshold of 40. The sign tail was
$2^{-71}$. These apply only to simulated signals in this experiment.

Correct strong additions rose from 236 to 241. Both policies retained
224 correct isolated long clocks. Each sent one extra call on an
isolated train.

## The same number of reviews

Each policy used exactly 40 slots in each of seven rounds. Each
round contained one version of each star. The [priority rule](Priority.md)
can replace up to two members of its own period selector's top 40,
using the consistency of the excess in early and late observations.

| Periods and order | Faint | Strong | Correct total | Off target | Unlabelled |
|---|---:|---:|---:|---:|---:|
| Six, previous margin | 31 | 225 | 256 | 19 | 5 |
| Six, limited swaps | 36 | 224 | 260 | 16 | 4 |
| Expanded, previous margin | 40 | 222 | 262 | 15 | 3 |
| Expanded, limited swaps | **48** | **220** | **268** | **11** | **1** |

The combined change gained 17 faint reviews and displaced five strong
ones. Of the net 12 additional correct reviews, the [two-order
decomposition](Methods.md#which-change-earned-a-review) assigns seven
to generating periods and five to ranking. Eight fewer off-target
and four fewer unlabelled calls made room. The unlabelled cases could
still be interesting. The number of eligible calls left waiting grew
from 73 to 149. The review budget held, while the upstream workload grew.

* Removing any one star, including all seven versions, left a gain of
  9–13 correct reviews and 16–19 faint reviews.
* At 32 slots per round the combined method retained 19 faint and 200
  strong, compared with 9 faint and 205 strong. Off-target reviews
  fell from nine to five.
* Unrestricted ranking on the expanded search retained 107 faint and
  161 strong at 280 slots. It had exactly the same total correct as
  limited swaps. It would have displaced another 59 strong signals.

These are artificial review queues. Neither their composition nor the
number of waiting calls estimates the real sky rate.

## Why it stays experimental

**One of 19 requirements failed.** On the pure and varying controls,
the same five hosts passed as extra dips under both policies. The new
selector kept every baseline period on these controls. The absolute
limit of two failures still applies. Five out of 384 is 1.30% observed.
That sample does not rule out a mean failure probability of 2% at the
planned evidence level.

[After opening the answers](Failures.md), we separated the contributions
of the original observations and the added short train at the fitted
clocks. On two stars the fit counted ordinary injected eclipses as
extra depth. On three, most apparent excess came from the background.
One is a catalogued binary with a half-period ambiguity. A better test
would ask whether competing short periods or alternating eclipse depths
can account for the signal before attributing it to a second source.

## Did real binaries favor the new periods?

We [enrolled known binaries](Physical.md) separately. A match below
means the selected long period divided by the fitted divisor agrees
with the assigned reference. This is a check of the short orbit only.

| Reference | Enrolled | Searched | Short match | Half period | Exact and passed station checks | Changed choice |
|---|---:|---:|---:|---:|---:|---:|
| Gaia radial velocities | 12 | 12 | 6 | 2 | 5 | 0 |
| Gaia eclipse periods | 44 | 41 | 14 | 13 | 0 | 0 |
| Historical Kepler eclipses | 24 | 24 | 14 | 3 | 4 | 0 |

Three inputs failed coverage or ordering checks. Of 77 searched
systems, 36 lacked a supported train and all 41 remaining scans fell
below the switching threshold. These are real observations, but there
were **no competing decisions to adjudicate**. The no-loss checks
therefore provide no affirmative evidence of an improvement in nature.
No new object was verified.

## Recount and limits

In a checkout with the [pinned dependencies](../joint17/lock.json),
run from this directory.

```sh
python -BI recount.py | cmp - report.json
```

This checks the [lock](lock.json), [assignment receipt](receipt.json),
[forecast seal](seal.json) and [post-reveal join](join.json), then
recomputes the [report](report.json) from the [anonymous decisions](votes.jsonl).
See [what the commitments cover](Methods.md#what-can-be-verified-publicly).
The labels and raw observations remain with the operator. The same
operator controlled scoring and reveal. A public recount cannot prove
independent custody or reproduce the photometry from digests alone.

The [timed run](cost.json) on an RTX 3090 host completed 2,716 searches
in 589.5 seconds, including CPU checks. That was 39,164,714 grid trials
and 1,449,627 supported period-and-phase masks. The rate of 4.61
tracks per second excludes acquisition, injection and transfer. These
tracks reuse stars. The service continued its broader search.

For a new replication, use an isolated copy of the scripts, a fresh
station snapshot and updated exclusions. Keep the published trial intact.

1. Follow [enrollment](Enrollment.md) with `population.py freeze WORK`
   and [reference selection](Physical.md) with `physical.py freeze WORK/real`.
   Publish each commitment before its corresponding `acquire` command.
2. Run `custody.py freeze WORK` and publish the lock. Run
   `custody.py prepare WORK` and publish `WORK/packet/receipt.json`.
3. Transfer the anonymous packet only. On the scoring host run
   `experiment.py PACKET INSTALL` and publish its returned digests
   as `seal.json` before opening the labels.
4. Return `forecasts.json` and `cost.json` to the working directory.
   Run `recount.py --reveal WORK` once and save the output. The
   optional `attribution.py WORK` is for post-reveal diagnosis only.
