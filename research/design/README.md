# Did we need a different observation?

**18 December 2026. Keep both changes experimental.** We gave six
methods the same 4,096 simulated stars in groups of four. Each group
had one slot for human review. A method earned the slot by choosing
a real injected signal on the intended star and getting its period
right. It could leave the slot empty.

The biggest gain came from asking what else could explain a dip.
With the **same earliest follow-up**, the new ranking earned 485 correct
selections against 450 for the [previous ranking](../selective/).
Letting the new method pick a different visit earned 484.

## What changed

* The [visit planner](Planner.md) asks how much a measurement could
  tell us about a predicted repeat, a second eclipse, another period
  or a missing event. It averages over uncertainty in the clock and
  the depth. It then divides the expected information by the size of
  the download. A visit with no distinguishing measurement earns zero
  even if its nominal precision is high.
* The [competing explanations](Rivals.md) include eclipsing binaries,
  offset sources, stellar variation, noise, instrumental artifacts and
  another period. The score orders existing nominations. It cannot
  correct an incorrect period or supply calibrated odds of a planet.

For context, [Loredo et al.](https://arxiv.org/abs/1108.0020) describe
information-based scheduling for exoplanet observations. [TRICERATOPS](https://arxiv.org/abs/2002.00691)
models false positives including nearby sources, and [TRICERATOPS+](https://arxiv.org/abs/2508.02782)
incorporates multi-colour measurements. Our simplified models address
selection under limited bandwidth and review time. We did not benchmark
against those packages.

## Blind result

Each follow-up policy could spend at most the price of that star's first
visit. Every policy inherited the exact same period for each of the
1,420 nominees. The 198 queues without a nomination stayed empty.

| Visit | Ranking | Correct | False reviews | Wrong period on a target | Modeled GB |
|---|---|---:|---:|---:|---:|
| None | Original K | 447 | 379 | 26 | 0 |
| Earliest | Previous | 450 | 376 | 26 | 5.639 |
| Information per MB | Previous | 450 | 376 | 26 | 5.179 |
| Earliest | Competing explanations | **485** | **341** | 28 | 5.639 |
| Information per MB | Competing explanations | 484 | 342 | 28 | 5.179 |
| Earlier leverage rule | Competing explanations | 480 | 346 | 30 | **4.821** |

The wrong periods are included in false reviews. The simulated prices are
decimal gigabytes. Each follow-up policy purchases one visit per nominee.
The table gives counterfactual costs for separate policies.

The [predeclared rule](Protocol.md) required every comparison and safeguard
to pass together. The [combined result](simulation.json) met the main gain
threshold. It won 49 queues and lost 15 against the previous method with
the earliest visit. That adds **34 correct reviews** in 1,024 slots,
a gain of 3.32 percentage points. The conservative paired 95% interval
is +0.86 to +5.75 points. The exact one-sided probability under equal
performance is 0.0000122.

Three findings prevent promotion.

1. Holding the new ranking fixed, changing the visit won two queues and
   lost three against the earliest visit (one-sided p = 0.8125).
   The new selector spent 8.16% fewer modeled bytes. We have not shown
   that the two methods are equivalent in accuracy.
2. Against the earlier leverage selector with the new ranking, it won
   eight and lost four (p = 0.19385) while costing more.
3. Wrong periods rose from 26 to 28 against each original baseline.
   Better overall yield cannot waive this safeguard.

[Inspect the 1,024 individual decisions](slots.csv). The columns follow
the [policy names](Protocol.md). A row records the outcome of each
selection. The three timing-error labels are exploratory subdivisions.
A wrong period within 1% of truth is `near`, one within 0.2% of half
or twice the true period is `harmonic`, and the rest are `other`.
Among the 28 errors, 14 were near, ten harmonic and four other. Of the
49 gains over the earliest previous method, 20 displaced binaries,
13 displaced artifacts, 11 displaced blends, four corrected the review
choice after a wrong period and one displaced a noise control. These
changes replaced the selected star. A star's proposed period never changed.

## How much room was there?

After scoring, we [opened every affordable simulated visit](Bounds.md).
With the competing-explanations ranking fixed, the 1,024 queues split
into four disjoint groups.

| What could a visit selector accomplish? | Queues |
|---|---:|
| No correct nomination exists | 469 |
| A correct nomination exists but never wins | 61 |
| Correct for every affordable visit assignment | 469 |
| Success depends on which visit is selected | 25 |

Even perfect foresight could earn only **494**, nine more than the
earliest visit. This [upper bound](bounds.json) is exact for this draw
and fixed ranking. The initial nomination and the ranker are much more
consequential here than visit scheduling.

The supplementary calculation with the competing-explanations ranker
and Kepler alone earned **478**. The earliest T observation gained ten
and lost three relative to that calculation. The planned observation
gained ten and lost four. Most of the apparent improvement was already
available in Kepler. This diagnostic was outside the six-arm gate.
It cannot authorize a change.

## Previously observed stars

We [replayed](historical.json) the 942-position development archive on
the station. The same 741 positions qualified for a visit. The forecast
used the first-instrument fits and a list of previously successful
extractions with dates and sizes. It never saw T flux or measured noise
to make its choice. An archive filtered this way overstates the
opportunities available before a first download.

| Policy | Archived bytes | Some distinguishing samples | Nominal separation ≥ 3 noise units |
|---|---:|---:|---:|
| Earliest | 2,239,879,998 | 560 | 47 |
| Earlier leverage rule | 2,205,134,976 | 622 | 50 |
| Information per MB | 2,207,718,336 | 621 | 47 |

We reproduced the [earlier decisions and totals](../joint/) before
comparing the new rule. It changed 207 visits relative to earliest.
On the stronger sensitivity measure there were four gains and four
losses. The new model using those visits raised 73 priorities, lowered
15 and left 653 unchanged relative to the same physical ranking using
only Kepler. The archive lacks centroid series. Its flags for possible
binaries and other explanations require independent checks. These
stars have no trial truth labels. This exercise consumed no new sky data.

## Reproduce

We froze the [population](Population.md), detector code and decision
rule, committed a new seed hash, committed all visit choices, then
committed the rankings before scoring. Two machines produced identical
[digests](seals.sha256) for one draw. One operator controlled both.
Reproduction does not establish independent custody. The seed is now
public and this draw is retired.

From the repository root with NumPy 2.5.5 and SciPy 1.18.1, the following
commands regenerate the public results offline. Exact hashes can depend
on numerical libraries. A mismatch requires investigation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
r=research/design
python -BI "$r/experiment.py" recount --workers 4 | diff - "$r/simulation.json"
python -BI "$r/bounds.py" --workers 4 | diff - "$r/bounds.json"
python -BI "$r/slots.py" --workers 4 | diff - "$r/slots.csv"
```

The station replay requires the original private measurement store and
the earlier sealed plan. The following commands reuse the stored files,
check the archive budget and refuse changed results.

```sh
data="$HOME/.local/share/forbit"
python -BI "$r/archive_replay.py" plan "$data" --workers 4
python -BI "$r/archive_replay.py" replay "$data" --workers 4 | diff - "$r/historical.json"
```

The next useful test would isolate the competing-explanations ranking
on different backgrounds, comparing Kepler alone and the same fixed T
visit, with explicit protection for nearby periods and harmonics. It
would need its own frozen data and a prospective sky comparison before
production use. No ranking changed in the live survey.
