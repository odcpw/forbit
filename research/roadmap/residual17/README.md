# 17 · More recoveries, almost no change in the review queue

**18 December 2026 · Retire the alternate seed as a standalone candidate.**
The [simple fallback](Design.md) helped find injections on previously
used Kepler light curves. The gains were too small at fixed review
capacity to justify using new stars for a blind test. No change to the
live search.

## What reached the list?

The four complete panels each offered seven rotations of the same
384 backgrounds. We changed only the early period proposal. Both
procedures used the [same limited substitutions](../lattice/Priority.md),
tie ranks and number of occupied slots. These are simulated queues
before the six additional checks. A slot is a proxy for work. We did
not measure human review time.

| Cap per rotation | Occupied | Faint | Strong | Total correct | Off target | Unknown |
|---|---:|---:|---:|---:|---:|---:|
| 40, original | 1,120 | 202 | 891 | 1,093 | 23 | 4 |
| 40, alternate | 1,120 | 190 | 904 | 1,094 | 22 | 4 |
| 32, original | 896 | 68 | 813 | 881 | 14 | 1 |
| 32, alternate | 896 | 61 | 822 | 883 | 12 | 1 |

At 40 there were 23 substitutions. We gained 13 strong and lost
12 faint slots, a net gain of one. Giving a faint recovery more than
13/12 the value of a strong one reverses even that gain if other costs
are equal. At 32 there were 17 substitutions. These comparisons reuse
observations and cannot be treated as independent trials. In the two
complete panels with all six additional checks, the total correct
changed from 558 to 559 at 40 and 447 to 448 at 32.

## Before limiting the queue

Use the original success definition, including the proposed long
period, both endpoint phases, short divisor, joint evidence and
station flags. Keep missing stars in the denominator. The 100 stars
used in development reproduced 52 → 54 faint and 75 → 80 strong.
They are excluded below, and the partial fifth panel stays out of
the queue comparisons.

| Retired sample | Hosts | Faint before → after | Strong gains | Strong losses |
|---|---:|---:|---:|---:|
| [Lattice](../lattice/) | 384 | 160 → 163 | 1 | 0 |
| [Rivals](../rivals/) | 384 | 161 → 162 | 8 | 0 |
| [Uncertainty](../uncertainty/) | 384 | 179 → 181 | 8 | 0 |
| [Detuning](../detuning/) | 384 | 169 → 169 | 4 | 0 |
| [Geometry](../geometry/), remainder | 284 | 113 → 115 | 10 | 0 |
| Total | 1,820 | 782 → 790 | 31 | 0 |

Strong recovery rose from 1,164 to 1,195. No previous correct
faint recovery was lost. The 16 ordinary control hosts with an alert,
17 wrong faint calls and 11 wrong strong calls were unchanged.
The same backgrounds carry several versions. These successes cannot
be added to estimate a number of unique stars or discoveries.

**Difficult alternatives.** On the three panels with six common
checks, the separate stress versions still matter. Including the
development backgrounds, extra calls on exact alternating twins
went from 562 to 565 of 768. A second source cannot be inferred
from that pattern. Calls on displaced shoulders went from 270 to
272. On drifting overlaps with a planted addition three calls
appeared and one disappeared. These count alerts, irrespective of
period correctness. The [full breakdown](report.json) keeps these
versions out of the queue and primary recovery estimates.

## Is another panel worth spending?

For planning only, use the [previous sign bet](../detuning/Interventions.md).
A paired win multiplies the evidence by 1.5 and a loss by 0.5.
At fixed size $n$ let $K$ be the number of discordances, $W$ the
wins. The product reaches 40 when $W \log 3 - K \log 2 \ge \log 40$.
For independent, identically distributed hosts with win and loss
probabilities $w,l$, [sum](review.py) the binomial tail for
$W|K\sim\mathrm{Bin}(K,w/(w+l))$ over $K\sim\mathrm{Bin}(n,w+l)$.

Even using all eight faint gains and zero losses as future rates,
the chance of reaching that single threshold is about **0.001% at
384** and **14.5% at 1,536**. At 3,072 it would be 86.5%, falling
to 6.1% with just one additional loss per 384. These are scenarios
under a model, before safety or review requirements. The pilot
does not establish a true zero loss rate. Keep new stars in reserve.
A more useful comparison would search for an independent residual
signal after fitting the dominant train. This fallback only tries
another seed for the same train model.

## Recount

[retired.py](retired.py) verified historical inputs and used only
early quarters to propose changes. Across all versions including
training and stress cases, 9,042 calls to the fallback changed 165
proposals. The first technical replay stopped at an empty window
without writing any scores. [fixed.py](fixed.py) restored the
[existing empty-event rule](../detuning/Restart.md) and reran the
same assignments on the station. The 165 previous decisions all
matched their sealed originals. Both sides used a fixed clock.
No later re-optimization or selection between clocks was allowed.

From this directory, regenerate the report from the original published
votes, [anonymous changes](changes.json) and stress counts.

```sh
python -BI review.py | cmp - report.json
```

An independent private calculation repeated the recovery and queue
counts from the original periods and fits. The operator keeps the
arrays, exact clocks, identity joins and fixed-check output private.
The original votes and changes allow independent counting. This
retrospective exercise cannot provide fresh validation.
