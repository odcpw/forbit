# Can a light curve tell us when we picked the wrong orbit?

**The proposed ranking failed blind validation.** At the same review budget
the conventional method agreed with spectroscopy 31 times in 75 decisions.
The new ranking agreed 30 times. It changed just one selection, in the
wrong direction. Neither simulated comparison improved. Keep the live
search and the review policy unchanged.

A star that dims every two days might be in a four-day orbit. To test
whether we can spot the mistake, we started with orbits measured from
stellar velocities, hid their periods and asked both methods to rank
forecasts from TESS photometry. This covers roadmap questions 05 and 17.

## 05 · External periods

[Select by spectroscopy](References.md) → [lock the comparison](Protocol.md)
→ [search without labels](clocks.py) → [open the answers](score.py).

Of 1,881 Gaia spectroscopic systems, 260 entered the TESS study after
matching, history exclusions and sector caps. The main group had 228.
Another 18 had Gaia eclipse catalogue entries and 14 others had short
periods. No main-group target passed the additional SB9 corroboration
screen. We measure agreement with an external catalogue. Spectroscopy
does not guarantee a visible eclipse or a correct source association.

| Data | Enrolled | Measurable | Reference in fitted alternatives | Winner matched |
|---|---:|---:|---:|---:|
| Main, Gaia period ≥2 days | 228 | 227 | 72 | 40 |
| Short period, outside Gaia eclipse list | 14 | 14 | 13 | 8 |
| Gaia eclipse list, any period | 18 | 18 | 18 | 15 |
| Injected primary only | 192 | 189 | 122 | 97 |
| Injected primary and secondary | 192 | 189 | 128 | 80 |

Agreement means within 1%. The last two rows share backgrounds. The
Gaia eclipse group may share upstream photometric information and contains
stars already known to eclipse. Pooling it with the main group would
hide a large selection effect.

The conventional method scores all observed times on withheld days,
including flat intervals where a rival predicts a dip. The new rule caps
that score by [how far apart the forecasts remain](Theory.md) after
allowing dilution, a drifting background and one damaged day under each
explanation. No star changes its fitted period between rankings.

| Fixed review budget | Decisions | Conventional disagreements | Capped disagreements | Replaced selections |
|---|---:|---:|---:|---:|
| Main | 75 | 44 | 45 | 1 |
| Main, below five days | 32 | 17 | 18 | 1 |
| Main, at least five days | 43 | 27 | 27 | 0 |
| Injected primary | 67 | 20 | 23 | 8 |
| Injected pair | 67 | 26 | 28 | 4 |

The top quarter is rounded up **within** each four-sector and reference
period cell. This explains the 75 slots. The evaluation uses the hidden
reference only after forecasts are sealed to balance difficulty. It
cannot define a live queue. Of 22 occupied main time groups, 21 tied and
one worsened. The one-sided sign probability is 1. This gives no evidence
of improvement and little power to distinguish small effects.

### Why a strong score still failed

The held margin reached 25 in 39 main cases. Thirteen disagreed with
Gaia. Requiring a robust distance of at least five left six disagreements
among 20. That stricter filter also dropped 12 agreements. The matched
budget comparison above is the decision criterion.

In a **post-readout** analysis we separated two failures. In 155 of the
227 measurable cases no fitted alternative matched the reference. In
another 32 a match existed but lost. Eight of the 13 strong disagreements
lacked a matching alternative. The first group could reflect a quiet star,
a missed period, an incorrect association or a faulty reference. Reranking
this same finite set cannot supply the missing period.

We also checked a sharper counterexample. For identical primary and
secondary profiles separated by half an orbit, summing both periodic
trains of a pulse f gives

    Σₖ [ f(t − kP) + f(t − kP − P/2) ] = Σⱼ f(t − jP/2).

The even and odd indices exhaust the right side. Exposure averaging,
gaps and multiplication by the same background preserve equality. An
algorithm forced to choose between these two ideal explanations under
equal priors must err half the time, even with noiseless data. Real
binaries can have additional signatures.

The simulator produced 30 such examples. [Replaying the draws](explain.py)
verified half-cycle symmetry on the observed times and a dense grid. Among
28 measured cases, 18 winners chose half the injected orbit. Five of these
had a strong margin and **three also passed the distance cut**. A finite
set of fitted shapes can miss the identical physical alternative even
when a period near it is present. This limits the interpretation of a
large distance. No new filter was selected from these examples.

## 17 · Which secondary warnings depended on the injected eclipse?

We reran the complete experimental search on each of three versions of
each background. We kept failures at intake and after fitting. All 452
files arrived, three tasks failed the intake requirement and 826 of
836 slots yielded measurements. The 189 complete triplets give the
following paired result.

| Warning with primary alone | Warning with both | No warning with both |
|---|---:|---:|
| Yes | 15 | 6 |
| No | 38 | 130 |

Adding the secondary introduced 38 warnings and removed six. Fifteen
of the 53 warnings in the double arm also arose with just the primary.
Ten of those already appeared on the untouched background. The chosen
phase and period can change. Untouched backgrounds can contain real
variability. These counts cannot identify the cause of a particular dip
or yield a survey false-alarm rate. The earlier [long-period audit](../audit/extended/README.md)
remains unresolved.

## Check the result

From this directory, use Python 3.11+ with NumPy, SciPy and Astropy. The
recorded runs used Python 3.13, NumPy 2.5.5, SciPy 1.18.1 and Astropy 8.0.3.

```sh
python -BI ambiguity.py
python -BI score.py | cmp - report.json
python -BI explain.py
```

The [anonymous decisions](votes.json) support an offline recount.
In [the report](report.json), each threshold pair gives decisions and
disagreements. Warning bits are ordered untouched, primary only, both.
The [symmetry indices](symmetric.json) are a post-readout annotation.
They identify anonymous control rows. Verifying the original measurements,
injection draws or catalogue links requires the private archive.

[Protocol commitment](https://github.com/odcpw/forbit/commit/b000665c768257bce68be9f1d643b50baf717a63)
preceded retrieval. [Prediction commitment](https://github.com/odcpw/forbit/commit/75f8cd1926442d6eb94a85cdb9db66fbc61af26e)
preceded the join to the reference periods and injection key. Two machines
produced byte-identical predictions from the same anonymous packet. This
checks computational repeatability. One operator controlled selection and
scoring. Data are archival and the withheld days come from the same sector.

### Operator replay

Use a read-only copy of the original private files and clean output
directories. Recreate the reference pool with the original salt. Rebuild
the selection with the prior mask, the 96 target lists and MAST manifests.
Compare its digest to [the lock](lock.json). The source mask combines the
round-eleven timing pool's sky and imaging fields with prior TICs from
round-ten exclusions and enrollment, round-eleven history and pool, and
local reserve and roadmap TESS filenames. Keep this material outside Git.

```sh
python -BI references.py "$work"
python -BI enroll.py "$work" catalogs
python -BI enroll.py "$work" plan
python -BI enroll.py "$work" fetch
python -BI prepare.py "$work"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -BI forecast.py "$work/packet" --jobs 4
sha256sum "$work/packet/predictions.json"
```

Compare with [the prediction digest](seal.json) before copying the
prediction file to the private work root. In a disposable checkout
without output votes or symmetry indices, use `score.py --reveal "$work"`
and `explain.py --private "$work"`. All writes of study records are
exclusive. A new roster, mask or seed constitutes a different study.

TESS observations come from [NASA MAST](https://archive.stsci.edu/missions-and-data/tess)
with [MIT target lists](https://tess.mit.edu/public/target_lists/2m/).
See [reference selection](References.md) for ESA Gaia and SB9 sources
and [the mathematical note](Theory.md) for assumptions.
