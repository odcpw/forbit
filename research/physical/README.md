# Which changes survived a different sky background?

**19 December 2026. Period refinement passed both injection tests.**
It improved the reported period without changing which stars went
to review. The [earlier physical ranking](../design/) did not repeat
its original gain under the new noise and proposal conditions. All
methods remain in research pending a prospective sky test.

## At the same review capacity

We used separate draws for training (2,048 systems), the blind simulation
(4,096 systems) and 640 new injections on real, previously studied
Kepler and TESS backgrounds. Each queue has four hosts and one review
slot. Correct means selecting the injected target and getting its
period right. A blank slot earns no credit. A false review includes
either a control or a target with the wrong period.

| Method | Correct / 1,024 simulated | Wrong periods | Correct / 160 on measured backgrounds | Wrong periods |
|---|---:|---:|---:|---:|
| Original Kepler ranking | 418 | 131 | 36 | 34 |
| Previous selective follow-up | 421 | 130 | 37 | 34 |
| Physical model on Kepler alone | 419 | 127 | 48 | 24 |
| Physical model with first TESS visit | 426 | 127 | 48 | 24 |
| Same winners, refined periods | **454** | **99** | **58** | **14** |
| Expanded proposals alone with physical ranking | 477 | 118 | 55 | 25 |
| Expanded and refined, exploratory | 507 | 88 | 64 | 16 |

Read the [frozen protocol](Protocol.md), [simulated scores](simulation.json)
and [archive scores](archive.json). The anonymized [simulation](simulation.csv)
and [archive](archive.csv) tables contain one row per queue. No real
source identities are published. The labels refer to injected signals,
including when the background contains other genuine variability.

## 1. The physical model

We kept the [original likelihood terms and coefficients](../design/Rivals.md).
The [new generator](population.py) uses heavier noise tails, timing
variation and a wider range of secondary eclipse phases. In 37% of
draws by design, the proposal bank contains only a deliberately supplied
harmonic and distractors or else just random periods. Multiple conditions
changed together, so this test cannot identify a single cause of the shift.

Against the previous selective method, the physical model won 49 and
lost 44 simulated queues. The net gain of five fell short of 32
(one-sided paired p = 0.339). Against Kepler alone it gained eight,
but lost four correct selections in the weak-follow-up subgroup.
On measured backgrounds it gained 11 over the selective method while
recovering one faint target instead of two. The primary gate failed.

To isolate the contribution of each competing explanation we removed
one term from the mixture at a time. This does not refit any coefficient.
A positive number means including that term increased correct selections.

| Term included | Simulated change | Measured-background change |
|---|---:|---:|
| Eclipse or odd/even depth difference | +14 | +14 |
| Noise | +16 | +1 |
| Instrumental artifact | +3 | 0 |
| Blend | +2 | 0 |
| Competing period | 0 | 0 |
| Broad stellar modulation | −16 | +1 |

The eclipse term was the most consistent contributor. The activity
term was sensitive to the test population. The effects interact and
cannot be added. Missing centroid measurements in the archive limit
our ability to test blends. TESS changed no physical-model winner on
these measured backgrounds. Removing the activity term now would be
a new method requiring fresh data.

## 2. Timing and harmonics

The [resolver](Periods.md) evaluates every hypothesis on a common set
of potential events. In particular, it checks for intervening dips
where a shorter period predicts them and the original period does not.
It profiles out a local line, integrates over a positive depth and
averages over 189 joint epoch and period corrections per hypothesis.
It compares half the nominated period, that period and the two possible
parities of twice that period when the fit bank supports them.

* Simulated queues had 34 corrections and six regressions. The exact
  one-sided sign test gives p = 0.00000418. Of the corrections, 33
  fixed a nearby period and one fixed a harmonic. All six regressions
  were nearby errors.
* On measured backgrounds eight nearby periods and two harmonics were
  corrected. No previously correct decision was lost. These ten changes
  are a directional check. The backgrounds can share systematic noise.

The [post-test ledger](slots.py) defines a nearby error as a wrong
period within 1% of truth, and a harmonic error as within 0.2% of
half or twice the truth. It also checks a simpler explanation for the
gain. Resetting the physical winner to its original bank period before
the first box search produced only 320 and 41 correct selections.
Applying refinement to the original Kepler **winners** gave 455 and
42 correct selections. These last columns are exploratory. They
cannot qualify a different ranking for release.

## 3. Missing proposals

The [generator](Generation.md) keeps the existing bank and searches for
a way to nominate a previously skipped star. It uses separated dip
times, plausible cycle counts and folds that discount the largest
event. On the simulation, 322 new nominations included 152 correct
ones. Of those, 97 came from harmonic-only banks, 53 from random-only
banks and two from banks with a nearby proposal.

At review time it gained 51 correct slots over the physical ranker,
but correct faint selections fell from 51 to 45. On measured backgrounds
it gained seven slots by filling more queues, while false reviews
increased from 103 to 104. Expansion failed the safeguards. Combining
expansion with refinement gave the largest total, but this combination
had no independent promotion test.

## 4. How much confidence is justified?

We [calibrated](Calibration.md) the unmodified physical winner on
473 filled training slots. The [four probabilities](model.json)
estimate the chance of selecting the correct injected signal and
period given the score bin and a filled slot. A different ranking,
prevalence, review capacity or survey population can change that chance.

| Forecast | Simulated correct / filled | Measured-background correct / filled |
|---|---:|---:|
| 22.3% | 54 / 261 | 3 / 46 |
| 39.7% | 87 / 221 | 18 / 51 |
| 53.1% | 130 / 231 | 24 / 50 |
| 63.5% | 155 / 221 | 3 / 4 |

The simulated Brier score improved from 0.2482 to 0.2141 over the
training prevalence. The weighted absolute calibration gap was 2.88
percentage points, passing the synthetic checks. On measured backgrounds
the gap was **8.28 points**, above the five-point cap. The lowest bin
was especially optimistic. The 160 queues cannot supply 50 filled
reviews in each of four bins even at full occupancy. This cohort was
always a descriptive transfer check. Do not display these probabilities
as discovery confidence.

For context, [Thompson et al.](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/Thompson_2018_ApJS_235_38%281%29.pdf)
used injections and alternative noise controls to measure Kepler catalog
performance. Our test addresses a narrower question about a supplied
period bank and fixed review capacity. For the mathematics behind the
bounded-mean calibration intervals see [Waudby-Smith and Ramdas](https://arxiv.org/abs/2010.09686).

## Reproduce

We committed the [seed and forecast hashes](seals.sha256), froze
the calibration table before predicting either test cohort, and
committed both test forecasts before scoring. All three [seeds](retired.json)
are now retired. The simulation was reproduced byte for byte on two
machines using NumPy 2.5.5 and SciPy 1.18.1. Shared custody and the
same seed make this a reproducibility check on one draw.

From the repository root the following commands run offline. Exact
floating point hashes may depend on the numerical environment.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
r=research/physical
python -BI "$r/run.py" recount training --workers 4 | diff - "$r/model.json"
python -BI "$r/run.py" recount simulation --workers 4 | diff - "$r/simulation.json"
python -BI "$r/slots.py" simulation --workers 4 | diff - "$r/simulation.csv"
```

The archive commands require the original private development snapshot
and the matching metadata roster. They never download new observations.

```sh
data="$HOME/.local/share/forbit"
python -BI "$r/run.py" recount archive --root "$data" --workers 4 | diff - "$r/archive.json"
python -BI "$r/slots.py" archive --root "$data" --workers 4 | diff - "$r/archive.csv"
```

The next discriminating observation is a later, untouched event.
Fix the star, old and revised periods and their predicted windows
before looking at its flux. Measure timing error and missed events
on the same eligible visits. That test is still outstanding.
