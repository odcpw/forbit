# Which star lost the light?

Suppose we already have a candidate period and duration. We want to
identify its phase and distinguish a dip on the proposed star from a
similar dip next door. This is the problem solved by the
[conditional detector](detector.py). The [real-star study](Field.md)
uses a catalogue frequency and additional stars, and measures individual
events using an earlier timing model.

## The cost of unmixing two stars

At one cadence let the vector of pixels be

    y = P₁ f₁ + P₂ f₂ + 1 s + ε,       Cov(ε) ≈ Σ.

Each P is the integral of a Gaussian over each pixel, centred at the
catalogue position. Use a fixed 0.74 pixel width in each direction.
Take Σ diagonal with the squared median uncertainty of each pixel.
A spatially uniform sky s and the neighbour flux f₂ may change at
every cadence. With B = [P₁ P₂ 1], the minimum variance linear
target estimate subject to unit response to P₁ and zero response to
P₂ and sky has weights

    wᵀ = e₁ᵀ (Bᵀ Σ⁻¹ B)⁻¹ Bᵀ Σ⁻¹.

Indeed, minimizing wᵀΣw subject to Bᵀw = e₁ gives Σw = Bλ.
Substitution gives the expression above. We evaluate a pseudoinverse
of the whitened design, declining the fit if its column-normalized
condition number exceeds 100. The constraints apply to the model.
Catalogue error, optical wings, changing focus, shared detector noise
and unmodelled stars can all let light through.

Whiten P₁ and P₂ by Σ⁻¹ᐟ² and subtract their projections on the
whitened sky column. Call the results u and v. Set

    ρ = uᵀv / (‖u‖ ‖v‖).

Eliminating v leaves u − v(vᵀu)/(vᵀv). Its squared norm is
‖u‖²(1 − ρ²). That is the information left for one target flux
measurement under the working covariance. At ρ = 0.95 the variance
is inflated by a factor of 10.26 compared with a known neighbour.
A quiet neighbour can often be removed with a constant in time.
Allowing it arbitrary motion in flux then spends real sensitivity.

## The cost of filtering a competing clock

Use an orthonormal time basis Q for a constant, linear drift, both
pointing corrections and their three quadratic terms. The two filtered
arms estimate the strongest Lomb–Scargle frequency on the residual
neighbour series, using 1,601 grid points from 0.13 to 6 cycles/day and
local parabolic interpolation. If the peak power reaches 0.04, use
half that frequency and its next five harmonics, with both phases.
This accommodates a binary showing two eclipses per cycle.
Use the aperture if spatial deblending failed. Build Q again, discarding
singular modes below 10⁻⁹ of the largest.

For the extracted time series z, a circular in-transit indicator b
and nonnegative depth a, profile the nuisance coefficients out of
‖z + ab − Qβ‖². With M = I − QQᵀ the result is ‖M(z + ab)‖². Thus

    I = bᵀ M b = count(b) − ‖Qᵀ b‖²
    â = max(0, −bᵀ M z / I)
    Z = −bᵀ M z / (σ √I).

Subtracting variability from z alone and treating every in-transit
sample as independent information gives the wrong denominator.
Circular sums of Mz, 1 and each column of Q evaluate all phases.
Use ceil(10P/D) phase bins for period P and duration D, rounding
the box width to the nearest bin. Require at least six samples
and I greater than 40% of their count. Take σ as the larger of
propagated noise and 1.4826 times the median absolute deviation of Mz.

Require the largest eligible Z to reach 5.5. At least three distinct
cycles must contribute a positive flux deficit and the largest must
contribute at most 65% of the total. Failure leads to abstention.
The peak includes phase selection, nuisance estimation and possible
time correlation. Z is a ranking statistic without a calibrated
survey false-alarm interpretation.

## Testing the location at that phase

In the separated arm, project the time-by-pixel matrix onto −Mb/√I,
whiten the resulting difference image and call it d. For either
sky-subtracted unit vector p = u/‖u‖ or v/‖v‖, the best single
positive loss has amplitude max(0,pᵀd). Its reduction in squared
residuals is that amplitude squared. Require positive target
amplitude and at least nine more units of reduction on the target
than the rival. Both models see exactly the same timing template.
The statistic compares two single-source explanations. It is neither
a probability of planetary origin nor an independent confirmation
of the phase selected on these pixels.

## A limit worth testing next

There are two ways to lose information here. Under separable white
noise the current two projections retain a fraction
(1 − ρ²)(1 − γ²), with γ² = ‖Qᵀb‖²/‖b‖² after removing common
nuisances and using Q for the additional clock alone. That assumes
an arbitrary neighbour light curve **and** a nuisance clock in every
pixel. If the competing clock really belongs only to the neighbour,
a model containing just its product with the neighbour footprint
has a smaller nuisance space. For a normalized transit image
b ⊗ u and an orthonormal set of nuisance images qⱼ ⊗ v
(all vectors normalized), the sum of squared overlaps is ρ²γ².
The retained fraction becomes 1 − ρ²γ². The two factors must now
both be large to erase the transit.

This last calculation is an idealized design comparison. A boxy
binary may need many harmonics, the footprint may be wrong and the
residuals may be strongly correlated. A joint fit would have to
earn its advantage on new fields with realistic errors, especially
close pairs and faint sources. It played no part in this evaluation.
