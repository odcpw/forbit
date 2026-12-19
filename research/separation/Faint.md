# Can the review queue protect faint signals?

The [last expansion](../forward/combined.json) improved total recoveries
from 464 to 502 against the same physical ranking with refined periods.
But controls reviewed rose from 391 to 395, and correct faint selections
fell from 61 to 55. Requiring stronger events could aggravate that loss.
Instead we ask what each nomination contributes to the one review slot.

## A fixed nomination set

Keep exactly the hosts and refined periods offered by the [combined
detector](../physical/detect.py), including newly recovered hosts.
No arm can reject every difficult case to improve its error rate.
Only rank changes. This test cannot rescue targets that were never
nominated or repair an incorrect period. It can preserve a faint
original nominee when an apparently stronger addition is more likely
to be an eclipsing binary, blend, artifact or incorrect clock.

Use the [physical population](../physical/Protocol.md) and the same
grouping of four hosts in draw order, one opportunity to review each
group. Choose the highest score, resolving ties by smallest opaque ID.
Correct means an injected target whose period error accumulates at most
half a duration in 1,400 days. The generator labels a target faint when
its nominal primary strength is at most eight. This describes signal
strength rather than stellar magnitude. Weak follow-up means the
noise-normalized injected later signal has Euclidean norm below three.
Both labels stay out of the predictor.

## A decision rule trained on a retired draw

[Training](faint.py) uses the retired, previously published **simulation**
draw in [physical](../physical/retired.json). Check its forecast hash and
learn on all 2,189 nominations, before choosing winners. These include
144 correct faint recoveries, 763 other correct recoveries, 310 targets
with incorrect periods and 972 controls. Fit a single four-class ridge
model. No hyperparameter search, validation cohort fitting or resampling
of the old queue winners.

The features come from observed data and the proposal route. Measure
them at each winning host's original fitted box before timing refinement.
Use its physical score, whether expansion was required, log(1 + primary
contrast signal-to-noise), log(1 + effective events), log duration
fraction, later support and availability, binary and blend terms,
centroid availability, the two [broad](../design/Rivals.md) and
[conditional](../forward/Competition.md) activity diagnostics, an
additional secondary scan, odd/even evidence and competing-period term.
Clip each feature to [−8, 8], with an absent period rival mapped to −8.
Round to eight decimals. Standardize using nomination means and
population standard deviations from the retired draw only.

The extra scan allows eccentric eclipses outside the original phase
interval. With duty fraction h use endpoints max(0.1, 2h) and
1 − max(0.1, 2h). Average the primary instrument's [secondary
likelihood ratios](../design/rivals.py) across floor(2/h) equally
spaced phases clipped to 17–257 samples. Take the log **after** averaging,
so scanning more phases is not itself evidence for a secondary.

For a standardized row x including an intercept, fit a matrix B
with one column per class and q(x) = softmax(xB). Minimize

    −Σᵢ log qᵢ(true class) + 2 Σⱼ>0 Σₖ Bⱼₖ².

The intercept row is unpenalized. The gradient is Xᵀ(Q − Y) plus
four times the slope matrix in slope rows. The penalty corresponds
to independent normal priors of scale 0.5 on standardized slopes.
Use L-BFGS from zero, save [coefficients](faint-model.json) to six
decimals and centers and scales to eight decimals.

For each host rank by the estimated review value

    U = 2 q(faint correct) + q(other correct) − q(control).

A correct faint review earns one extra point. Spending the slot on
a control costs one. A target with the wrong period earns zero. These
are research preferences fixed before evaluation. Under independence
between hosts and adequate class estimates the largest U maximizes
expected value in each group. The class estimates can shift with the
generator, proposal algorithm, sky background and signal prevalence.
They are unsuitable as astronomical probabilities.

## Fresh test and safeguards

Freeze the code and fitted model before drawing a fresh independent
4,096-host simulation with 1,024 groups. For each comparator separately
count groups won W and lost L on correct reviews. For faint comparisons,
replace the success indicator by correct **and** faint. For independent
identically distributed groups, under no improvement, a discordant
group favors the new rule with probability at most one half. Use the
one-sided binomial tail from W in W + L trials. No discordances gives
probability one.

Require all conditions together.

* Total correct reviews must gain at least 32 over each of the previous
  selective and physical rankings and at least one over each of the
  refined and combined rankings. Every comparison requires p ≤ 0.01.
* Correct faint reviews must increase over the combined ranking with
  paired p ≤ 0.01.
* Against every comparator forbid increases in controls, wrong periods,
  false reviews or empty slots, and any reduction in correct faint or
  weak-follow-up decisions. A false review is a control or a wrong clock.

The combined claim is a conjunction. A single failed criterion blocks
it. The count safeguards are observed-sample checks, without any
guarantee of population noninferiority. This new random draw uses the
same synthetic population as training. Even a full pass requires new
observational validation before adoption.

## Reproduction

Use one BLAS thread per worker. From this directory, the following
replay regenerates the earlier forecasts, fits the retired model,
then separately reproduces the new test from published seeds.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI faint.py train --workers 5 | diff - faint-model.json
python -BI faint.py recount --workers 5
```

For the original fit, `train --previous PATH` reused the checked
retired forecasts. Exact hashes depend on the numerical environment.
The live trial sequence for a new private directory is as follows.

1. Run `python -BI faint.py prepare PRIVATE` and commit the seed
   and model tags with the separate pixel seed in `seals.sha256`.
2. Run `python -BI faint.py predict PRIVATE --workers 5`. Commit
   the resulting forecast hash alongside the pixel forecasts before
   scoring either. Prediction uses no labels. The generator internally
   uses hidden parameters to simulate the curves.
3. Run `python -BI faint.py score PRIVATE`. Retire the 32-byte seed
   as hex in `retired-faint.hex`. The same operator controls the stages.
   The commitments establish integrity, without independent custody.
