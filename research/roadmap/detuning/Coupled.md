# Does the extra depth survive a joint timing correction?

The [previous timing check](../uncertainty/Ephemeris.md) corrected a
short train using a common depth and kept the extra template fixed.
On [retired row 72](../uncertainty/Failures.md), the correction
predicted when the last short eclipse would occur to within 2% of
a duration. Yet the additional pulse practically disappeared from
the fit. The two trains can share a timing error. In that case
moving only one template can give the wrong answer.

The [coupled check](coupled.py) asks whether **both** pulses could
follow the same displacement while retaining distinct depths. It
keeps the submitted period, epoch, divisor and event windows fixed.
It estimates no new clock from the later data. Apply this diagnostic
to timing or quarter holds and to all accepted extras with divisor two.

## A common error, two pulse shapes

Reuse the [early timing estimate](../uncertainty/ephemeris.py) from
intervening events through quarter 11, with the original eclipse
shape. In submitted duration units the time error on short cycle
$j$ is $\delta_j=X_j b$ where $X_j$ contains a constant and centered,
scaled event time. Take the marginal mean $m$ and covariance $C$ of
the two timing coefficients. Refit short depth at each timing point
instead of fixing it to the early median.

Use the same seven values of $b=m+Lz$ in both blocks, with
$LL^\top=C$ the Cholesky factorization. Give the origin weight
$1/2$ and the six vertices of a regular hexagon of radius two weight
$1/12$ each, starting on the first coordinate axis. This integrates
polynomials through degree five under a bivariate standard normal.
Central symmetry kills odd total degrees. Angular averaging on six
directions is exact through degree five, since no nonconstant Fourier
mode of order through five is a multiple of six. The radial second
and fourth moments are $2$ and $8$. The actual fit is nonlinear, so
the integration remains approximate. Abstain if the clock fit fails
or any timing point moves an event more than 0.4 durations.

At each point, evaluate the [exposure-integrated
trapezoid](../joint17/model.py) at $x-\delta_j$ where $x$ is position
relative to the submitted center. The short pulse uses the previously
learned shape. The extra pulse uses a separate common template

$$
G(x) = \frac{1}{3} \sum_{s\in\{0.8,1,1.2\}} T(x-\delta_j;s,0.20)/s.
$$

Here $s$ is relative width and the last argument is the ingress
fraction. Dividing by width gives equal integrated area before sampling.
The template summarizes a specific range of possible geometries. For
fixed projections, independent Gaussian errors and an unknown width
drawn with these probabilities, the derivative of the mixture
log likelihood at zero extra depth is proportional to the residual
inner product with this mean template. Indeed the three null likelihoods
are equal and their derivatives average. This motivates a single
contrast without choosing a preferred width on the later light curve.
It does not give an exact mixture fit for a finite pulse.

## Fitting both depths on equal terms

In each event, project the observations, short template and extra
template off a constant, local slope and the **shifted** short
template's timing derivative. Skip a derivative of detrended squared
norm at most $10^{-12}$. Keep events with both projected template
squared norms above 0.3. Set the projected extra template to zero on
intervening events. The resulting design $A$ has columns

$$
H,\quad u_j H,\quad G\,\mathbf{1}_{j\bmod n=0},
\qquad u_j=(t_j-\bar t)/(\max t-\min t).
$$

$t_j$ denotes the submitted event time in this block. The short depth
can drift affinely within each block. This is more restrictive than
the original spline and permits a more precise comparison when short
events are sparse. It can miss nonlinear variability.

Define $e_3=(0,0,1)^\top$ and $v=A(A^\top A)^{-1}e_3$. The fitted
excess $d=v^\top y$ has zero response to either fitted short column
and unit response to the extra column at **this** timing point.
The derivative projection removes first-order short timing residuals.
It cannot remove arbitrarily large or event-dependent shifts.

For each of $K$ represented quarters, remove its contributions from
$A^\top A$ and $A^\top y$ and solve again, obtaining $d_{-k}$.
The clock, template and time scaling stay fixed for this check.
Require at least three quarters and condition number at most $10^6$
on the full and all deleted normal matrices. For the conditional
variance use the greater of the block's differenced-noise floor
and the quarter jackknife estimate,

$$
s^2=\max\left(\sigma^2 v^\top v,
\frac{K-1}{K}\sum_k(d_{-k}-\bar d_{-})^2\right).
$$

Separately for anchors and intervening eclipses define a quarter's
mass as $a_k=\sum_{i\in k}v_i^2$ restricted to that group. Its
effective number of quarters is $(\sum_k a_k)^2/\sum_k a_k^2$, or
zero without any mass. Equal mass on three quarters gives three.
This measures concentration of the estimate's sensitivity in the
working white-noise model.

## Combining the two blocks

At timing point $r$, write $d_r$ and $s_r^2$ as early and late
two-vectors. Using the common weights $w_r$ above, form

$$
\mu=\sum_r w_r d_r,\quad
V=\operatorname{diag}\left(\sum_r w_r s_r^2\right)
 +\sum_r w_r(d_r-\mu)(d_r-\mu)^\top .
$$

Shared timing errors enter the off-diagonal. Compute
$z_i=\mu_i/\sqrt{V_{ii}}$, correlation $\rho=V_{12}/\sqrt{V_{11}V_{22}}$,
and the discrepancy between the two depth estimates with their
covariance included. A supported fit requires all of the following.

* Both scores reach 1.25 and $(z_1+z_2)/\sqrt{2+2\max(0,\rho)}$
  reaches 3.5. Negative correlation cannot boost this combined score.
* $|\mu_1-\mu_2|/\sqrt{V_{11}+V_{22}-2V_{12}}\le 3$.
* In both blocks, at every timing point, both groups carry at least
  three effective quarters and every quarter deletion leaves positive
  excess.

These are conditional sensitivity scores. The early observations also
informed selection and the timing law. Conditions on coverage can
fail even at strong signal. Support cannot resolve two-to-one parity
ambiguity or distinguish a second source from a competing short period.
It can only inform a reconsideration of timing and coverage holds.

## Checks on retired data

The thresholds and shape choices were developed with these examples.
The three-quarter requirement matters particularly on row 380. Its
otherwise strong scores do not resolve the ambiguity.

| Previous study and zero-based row | Early score | Late score | Combined | Minimum effective quarters | Supported |
|---|---:|---:|---:|---:|---|
| Uncertainty 72, faint | 5.00 | 1.77 | 4.79 | 3.86 | Yes |
| Uncertainty 140, faint | 4.86 | 1.50 | 4.48 | 3.57 | Yes |
| Rivals 216, ordinary control | 0.67 | 0.28 | 0.68 | 3.67 | No |
| Rivals 380, ordinary control | 6.04 | 3.32 | 6.62 | 2.89 | No |
| Rivals historical binary extra call | 2.20 | 0.34 | 1.80 | 3.90 | No |

On these five examples, 70 block-by-node fits and their quarter
deletions agreed with direct least squares to within $10^{-8}$ ppm
in excess and error scale. A 25-point tensor Gauss–Hermite check kept
the two support decisions positive. It still gave no support to the
others, with 380 outside the allowed displacement on that wider
quadrature grid. Shuffling late values left the early clock estimate
unchanged across 78 applicable retired versions.

Among 68 correctly recovered two-to-one versions, 60 had estimates
and only 42 met these conditions. Six of seven applicable adverse
versions also had support, each with a separate rival explanation
already flagged. These examples show why this score would be risky
as a universal requirement or as permission to override other tests.
Only a new blind comparison can assess its incremental benefit.
