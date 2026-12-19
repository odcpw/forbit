# What probability does a filled review earn?

A queue of four systems yields at most one review. For each **filled**
slot keep the winning physical rank S and the indicator Y that the
winner is an injected target at the correct period. A genuine target
with the wrong period counts as zero. The [calibrator](calibration.py)
estimates

    P(Y = 1 | score bin of S, queue filled, fixed review procedure).

This is a property of the challenge population, its input period bank,
its review capacity and its selection rule. Its numerical value cannot
be read as the probability that a particular star hosts a planet.
A different mixture of targets and controls or a different period
selector can change this probability even at a fixed rank.

Train only on the winners of separate training queues. Fit the model
once, freeze it, and score each evaluation cohort separately. The
operator must enforce disjoint sources, backgrounds and queues. The
function receives no identifiers and cannot check this. Empty queues
have no predicted probability. Their counts and the overall yield
remain important in the main trial.

## A conservative score table

Partition training scores into four bins using the 25%, 50% and 75%
empirical quantiles. Each cut is the first score reaching the desired
cumulative fraction. Scores exactly at a cut enter the lower bin.
Identical scores always stay together. A tie can leave a bin empty,
in which case the support check fails.

Let k and n count training successes and filled slots. The constant
reference forecast is r = k/n. If training has only one class,
use (k + 0.5)/(n + 1) to keep logarithms finite and fail the gate.
For bin j with kⱼ successes in nⱼ slots set

    aⱼ = kⱼ + 16r
    bⱼ = nⱼ + 16.

This shrinks sparse estimates toward the same training rate, with
a fixed weight of 16 observations. This weight is a design choice.
It uses the training sample twice and has no independent prior
interpretation. Maximize the augmented binomial log likelihood

    Σⱼ [aⱼ log pⱼ + (bⱼ − aⱼ) log(1 − pⱼ)]

subject to p₁ ≤ p₂ ≤ p₃ ≤ p₄. For any block required to have a
common probability, differentiation gives p = Σaⱼ / Σbⱼ. When two
adjacent unconstrained estimates decrease, their constrained optimum
lies on their shared boundary. Repeatedly pooling adjacent violations
produces the monotone solution. Retain all four original bins for the
reliability audit even when adjacent forecasts coincide.

The motivation for fixed score groups is related to
[histogram calibration](https://proceedings.mlr.press/v139/gupta21b.html).
All uncertainty checks below use fresh outcomes conditional on the
frozen table. No guarantee for an unmodified histogram is assumed.

## Does the score carry useful information?

Measure quadratic loss (p − Y)² and logarithmic loss −log p for a
success or −log(1 − p) for a failure, in natural units. If the true
group rate is q, the excess expected quadratic loss over predicting q
is (p − q)². The corresponding log-loss excess is the Bernoulli
relative entropy from q to p. Both reward honest forecasts.
Report Brier skill as 1 − mean model loss / mean reference loss
using the quadratic losses.

Measure paired differences D = loss(r,Y) − loss(p,Y) on the same
winners. Positive values favor the fitted table. For each loss, obtain
the support [a,b] of D by evaluating **all four** fixed forecasts
at **both** possible outcomes. Using only observed extremes could
give misleadingly narrow bounds.

For a candidate upper bound m > a on the mean gain, take five fixed
fractions f in {1/16, 1/8, 1/4, 1/2, 3/4}. Compute

    M(m) = mean over f of ∏ᵢ [1 − f + f (Dᵢ − a)/(m − a)].

This is a finite mixture of [bounded-mean bets](https://arxiv.org/abs/2010.09686).
If the conditional expected difference at each draw is at most m, each
factor is nonnegative and has conditional expectation at most one.
Therefore E[M(m)] ≤ 1 and P[M(m) ≥ 40] ≤ 0.025. Each factor decreases
or stays constant as m increases. Invert this test by bisection and
take the lower endpoint conservatively. Apply the same construction to
−D for the upper endpoint. The two tails give at least 95% coverage
for each mean paired gain under independent identically distributed
filled queues. The intervals apply to gains, not to the skill ratio.

## Reliability and the decision

For each frozen bin evaluate the observed success fraction and
a two-sided exact binomial interval with tail probability 0.025/4.
The union bound covers all four bin rates together with probability
at least 95% in one cohort. An empty bin receives [0,1].
The reported weighted gap is Σⱼ |kⱼ − nⱼ pⱼ| / Σⱼ nⱼ using evaluation
counts. This descriptive quantity varies with sample size.

Require **all** of the following for a cohort to pass.

* At least 200 filled training queues, 20 outcomes of each class,
  and 40 training winners in each bin.
* At least 50 evaluation winners in each bin.
* Strictly positive lower bounds on both paired mean gains.
* Weighted gap at most 0.05 and every simultaneous bin interval
  entirely within 0.15 of its frozen forecast.

These tolerances screen for coarse usefulness. They cannot certify
individual high-confidence claims, especially in the extreme tail.
The paired intervals and the reliability bands have separate coverage
statements. Correlated exposures or repeated hosts can invalidate them.
A small or dependent real-background study supplies descriptive evidence
only. No passing challenge by itself authorizes promotion or outreach.
