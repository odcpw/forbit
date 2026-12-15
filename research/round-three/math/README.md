# What does a wider mask guarantee?

Consider one proposed event. Let x be the exposure times centred on the prediction, h the exposure-averaged second transit template and y the measured deficits. Mark as blocked every exposure that can overlap the first clock, allowing an uncertainty in the first clock of one integration time. This is the support model tested in [the CoRoT estimator](../blind/estimator.py).

Use linear weights w that vanish on the blocked samples and satisfy

    sum w = 0        sum w x = 0        sum w h = 1.

The first two conditions cancel any local constant and linear trend. The third gives unit response to the *assumed* second template. On the clean rows, subtract the fitted constant and slope from h to obtain r. With nonzero residual, set w = r / (rᵀr). On the clean rows this is a linear combination of 1, x and h.

## Exact statements

[Exposure.lean](Exposure.lean) treats an arbitrary finite list of rational-valued samples. The first theorem assumes a valid weight vector and exact clean-row model y = a + bx + dh. It proves that the estimated depth equals d, whatever the blocked samples contain.

The second theorem takes a calibrated projected weight w of the form u + vx + kh on clean rows. For any competing calibrated g on those same rows,

    sum w² = k
    sum g² = k + sum (g − w)² ≥ k.

For independent equal-variance measurement errors, the variance of a fixed linear estimator is proportional to this energy. Widening the mask restricts the available weights. It may raise the minimum variance or remove the possibility of a fit. This is the familiar least-squares projection argument. We make no priority claim. The proof checks the algebra under its input assumptions. It does not certify floating-point code, an exposure ephemeris, correlated stellar noise, the variance model, a selection-adjusted significance or the existence of a usable fit on every curve.

## When a single eclipse produces two apparent signals

The [five-sample proof](Leakage.lean) concerns observations at offsets −3, −2, 4, 5 and 8. A genuine eclipse at +8 lies outside the proposed dip but inside its trend-fitting window. Only part of the exposure at −2 lies inside the proposed dip. With exposures of 1,765.46 seconds and a 0.0832 day trial width, a real 10,000 ppm deficit at +8 creates a spurious fitted depth of **2,440.33 ppm**. With +8 excluded, the estimated false depth is zero. The model variance increases by **2.27%** in this particular design. [Exact rational coefficients](example.json) are computed independently by [example.py](example.py).

The trial uses 1,536-second bins and a finite-integration trapezoid for the injections. The estimator uses box templates. Their mismatch matters. Even on identical retained cycles, the mask can alter the response to a true second dip. The [measurement diagnostic](../diagnostic/README.md) quantifies that effect.

## Replay

Use Lean 4.36.0 and its standard library. Both files print their axiom dependencies. Use Python 3.10 or newer for the numerical example.

```sh
lean Exposure.lean
lean Leakage.lean
python -I example.py | diff - example.json
```
