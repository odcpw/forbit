# 05 · How much eclipse asymmetry survives compromised observations?

**Stop using event counts as evidence of a unique period.** In 1,050 synthetic
visits, every visit sampled both eclipse types. At 100 ppm depth contrast,
897 visits had an admissible pair of explanations for which even an ideal
forced decision has average error above 5% under the noise model below.
This is a necessary-condition diagnostic for a restricted problem.
Passing it does not verify any orbit.

## A tractable case of the deletion distance

Reuse [18's](Protocol.md) first planted clock, actual simulated gaps and
integrated 30-minute boxes at zero shift. Compare two depth levels p and s
alternating every half period against a single repeating depth t. The time,
duration and dilution convention are fixed. Set p = 400 ppm and s = 400,
300 or 200 ppm. The half-period explanation may choose **any common depth**.
Both explanations see the same missing observations. Allow at most b
arbitrary six-hour blocks under each explanation.

On the blocks where both are reliable, A and B are the sums of squared
fractions of exposures inside each type of eclipse. Minimize

    L(t) = A(p−t)² + B(s−t)²
    t* = (Ap+Bs)/(A+B)
    L(t*) = (p−s)² AB/(A+B).

When the total weight is zero, every depth fits. When just one type is
observed, its depth fits exactly. Otherwise the optimum lies between the
two depths. The identity works for continuous depths without a grid.

If two explanations can generate one observation, at most 2b blocks are
outside their common reliable set. Conversely one can allocate any such
deletions between the two explanations. On each deleted block copy the
reliable side. On the remainder take the midpoint. With arbitrary error
of norm at most ε per model, ambiguity is possible exactly when the minimum
remaining distance is at most 2ε. For a larger distance the triangle
inequality on the common good samples rules out a common observation.

Here no six-hour block contains both eclipse types. The code checks this.
For a fixed allocation j and 2b−j, delete the j largest primary weights and
the 2b−j largest secondary weights. This minimizes both remaining sums,
so it minimizes loss for every t, including the profiled optimum. Take
the minimum across the 2b+1 allocations, allowing zero-weight padding.
Thus two sorts and suffix sums suffice. A single sorting of residuals
at the untrimmed optimum need not minimize the refitted loss. Mixed blocks,
timing freedom and uncertain backgrounds need another argument.

[Contrast.lean](Contrast.lean) proves the rational squared-loss identity,
optimality given the normal equation, monotonicity and the common-sample
error inequality. The allocation argument and construction above are
paper proofs. The Lean file does not verify the floating-point program,
the mask or the probability model. [contrast.py](contrast.py) checks
all 3,125 combinations of four signed weights from {−2,−1,0,1,2} and
budgets zero through four against exhaustive rational enumeration. It also
checks the clean result by an independent least-squares fit on every visit.

## Noise comparison

For the two closest fixed forecasts, give their differing reliable samples
independent Gaussian noise of 150 ppm standard deviation. Allow the
unreliable side on deleted blocks to imitate the other distribution exactly.
Project onto the unit vector joining the two reliable means. In noise units
the midpoint is d/2 standard deviations away from each, where d is the
square root of the minimized energy divided by 150 ppm. With equal priors,
the likelihood ratio chooses the nearer mean, with error Φ(−d/2). For d=0
the error is 1/2. Any procedure required to handle this particular pair
without abstaining faces at least that average error. The adversary can
choose a different pair for each window. This does not estimate the
incidence of defects, binary prevalence or a survey error rate.

| Bad blocks per model | Visits with >2b distinct eclipses of each type | Median d at 100 ppm | Error above 5% at 100 ppm | At 200 ppm |
|---:|---:|---:|---:|---:|
| 0 | 1,050 | 2.499 | 897 | 32 |
| 1 | 1,048 | 2.225 | 942 | 177 |
| 2 | 915 | 1.800 | 995 | 454 |

With one bad block per explanation, 940 of the 1,048 count passes still
had a difficult pair at 100 ppm. Equal depths had zero separation on every
visit. The clean distance equals the expected noiseless profile contrast
in noise units. The corruption calculation shows how much that ideal
contrast can fall. The 5% line is an illustrative development benchmark,
chosen for interpretation. No survey threshold is being set.

**Decision.** Keep the calculation for demonstrating ambiguities. Neither
this fixed-clock comparison nor [the scored forecasts](README.md) measures
wrong orbital calls on independent binary labels. Before an orbital
classifier can advance, require independent references, block-isolated
predictions and equal decision coverage for difficult cases.

Run with Lean 4.36.0 and the Python environment for experiment 18.

```sh
lean Contrast.lean
python -BI contrast.py | diff -u contrast.json -
```
