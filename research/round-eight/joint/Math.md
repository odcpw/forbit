# Comparing two clocks with one, with eclipses and with background noise

**Question.** Which observations require their own clock once we let the primary depth, the secondary depth and the background vary together? Removing points near the first dip makes a second search fast. It also discards the overlap that can distinguish two explanations. We use masking for one proposal and restore every observation for the joint comparison.

Earlier work fits transits and spacecraft systematics together in [K2](https://arxiv.org/abs/1502.04715). [Taaki, Kamalabadi and Kemball](https://arxiv.org/abs/2004.14893) discuss Bayesian nuisance marginalization. The [2026 detection and false-alarm study](https://doi.org/10.1093/mnras/stag419) includes multiple candidates and a Bayes-factor statistic. Our experiment tests a particular finite set of rivals, analytic integration and conservative recurrence checks. We have no head-to-head comparison against those pipelines or claim to priority.

## 1. What the model sees

Use time in days and fractional flux. Let $y$ be **minus** the deviation from the 101-sample running median, so a positive fitted depth denotes dimming. The median step is nonlinear. The likelihood below is a working model for its output. It is exact for the stated Gaussian model conditional on fixed templates. Real stellar noise, filtering and peak selection violate those assumptions.

A clock has period $P$, middle epoch $h$ and full contact width $w$. Let $s$ be time from the nearest predicted transit, $a=0.18w$ the ingress duration and $D=1765.46/86400$ the exposure. Define

$$
g(s)=\min\left(1,\max\left(0,\frac{w/2-|s|}{a}\right)\right),\qquad
x_i=\frac{1}{D}\int_{s_i-D/2}^{s_i+D/2}g(u)\,du.
$$

The integral uses the piecewise quadratic antiderivative in [profile](model.py). It avoids subsampling errors at ingress. The synthetic generator uses its own 20-point integration and a range of ingress fractions.

For each proposed clock use all 27 combinations of period perturbation $\{0,\pm1.25D/T\}$ in fractional units over a span $T$, epoch shifts $\{0,\pm0.55D\}$ and width factors $\{0.86,1.16,1.46\}$. Center the epoch near the middle of the data to separate phase error from period drift. No proposed clock is supplied by the generator.

## 2. Remove the same background from every hypothesis

For a fixed template matrix $X$ with one or two columns, use

$$
y=B\gamma + X\beta+\epsilon,\qquad \epsilon\mid s^2\sim N(0,s^2 C).
$$

Each 1.5-day block has a separate constant and slope in $B$. The correlation inside a block is $C_{ij}=\exp(-|t_i-t_j|/0.03)$ with zero correlation across blocks. This OU covariance gives a linear-time whitening operator $W$. The first value of each block stays unchanged. Apply the following recurrence to the data and to every basis column, using original adjacent values.

$$
(Wz)_i=\frac{z_i-\rho_i z_{i-1}}{\sqrt{1-\rho_i^2}},\qquad
\rho_i=\exp[-(t_i-t_{i-1})/0.03].
$$

Let $U$ span the whitened drift columns orthonormally. Remove their span from all models. In a singleton block only the constant counts. The number of independent contrasts is $n=N-\mathrm{rank}(WB)$. The useful computation is the cross-product matrix

$$
G=(WZ)^\top(WZ)-[(WZ)^\top U][U^\top(WZ)],\qquad Z=[y,X_{\rm all}].
$$

Thus the blockwise sums and one matrix multiplication replace a dense inverse over thousands of cadences. Drift is removed on both sides of the regression. Removing it only from the light curve could suppress broad dips or give a template credit for fitting a discarded direction.

## 3. Integrate amplitudes and noise scale

Take projected and whitened quantities below. Use signed amplitudes with $\beta\mid s^2\sim N(0,s^2\lambda^{-1}I)$ and $\lambda=1/32^2$. Use $s^2\sim\mathrm{InvGamma}(\alpha,b)$ with $\alpha=2$ and $b=10^{-6}$, density proportional to $(s^2)^{-\alpha-1}\exp(-b/s^2)$. The signed prior keeps the integral analytic. The final decision separately checks the sign of both coefficients.

Write $A=X^\top X+\lambda I$, $c=X^\top y$, $R=2b+y^\top y$ and $k$ for the number of columns. Completing the square gives

$$
\|y-X\beta\|^2+\lambda\|\beta\|^2
=(\beta-A^{-1}c)^\top A(\beta-A^{-1}c)+y^\top y-c^\top A^{-1}c.
$$

Integrating first over $\beta$ gives a factor $\lambda^{k/2}/\sqrt{\det A}$. Integrating the remaining inverse-gamma kernel and canceling common factors against the no-dip model gives the implemented log ratio

$$
\ell(X)=(\alpha+n/2)\log\frac{R}{R-c^\top A^{-1}c}
-\frac{1}{2}\log\frac{\det A}{\lambda^k}.
$$

The posterior mean within this template choice is $A^{-1}c$. Both the determinant and the residual term matter when clocks nearly coincide.

### Why overlap matters

Let $d_j=x_j^\top x_j+\lambda$, $r=x_1^\top x_2$. For a pair, $\det A=d_1d_2-r^2$. The increment in explained sum of squares over fitting only the first column is

$$
\Delta=\frac{(c_2-r c_1/d_1)^2}{d_2-r^2/d_1}.
$$

The numerator asks how much support for the second component remains after allowing the first to explain their shared observations. The denominator is its remaining information plus prior precision. The extra determinant penalty is $\tfrac12\log[(d_2-r^2/d_1)/\lambda]$. Independent single-template scores miss both corrections. The ridge keeps the calculation finite for a duplicate column. It cannot identify two physically identical trains. Multiple isolated events still matter.

## 4. Average within explanations, compete across explanations

[The detector](detector.py) reuses both CUDA spectra. One comes from the unmasked series and the other from points outside the strongest train. It refines one more unmasked peak and finds the strongest remaining phase folded at the first period. The [protocol](Protocol.md) specifies the exclusions. Candidate production is still approximate and partly sequential. Pair fitting is simultaneous, and even a pair omitting the original strongest proposal can win.

| Explanation | Local alternatives |
|---|---|
| Background only | Relative log score zero |
| One train | 81 templates from three proposals |
| Eclipsing pair on one orbit | Primary and secondary at a shared period with separate phase, duration and depth, 243 combinations |
| Alternating events | Split the primary's even and odd cycles, 27 shared timing and width combinations with separate depths |
| Two clocks | Up to 2,187 pairs across distinct proposal banks, subject to period separation |

For each family average likelihoods, $L=\log\sum_j\exp(\ell_j)-\log m$, over its $m$ alternatives. Use the best individual pair for reported clocks and require the pair family to beat **each** rival by 25 natural-log units. A separate veto checks both estimated depths, isolated event coverage, bracketing local baselines, depth stability, an empirical signal-to-noise cutoff and repeatability on both halves of the observation. These checks reuse data.

**Interpretation.** The global search selected the templates. Averaging this local grid accounts for the multiplicity of that grid alone. A score difference of 25 cannot be converted to discovery odds. The binary rivals are anchored to the strongest primary, while the two-clock family can drop it. The model omits evolving spots, additional planets, eccentric timing variation and many instrumental systematics. The experiment compares complete algorithms with a common GPU budget and more CPU work for the joint arm. It cannot assign credit separately to the prior, competing families, extra proposal or recurrence checks.

## Numerical verification

Run `python -BI verify_math.py` in this directory. An independent computation projects out drift in original coordinates, builds the explicit dense noise covariance, adds $32^2XX^\top$ and evaluates the multivariate Student distribution with four degrees of freedom and shape multiplier $b/\alpha$. The two contrast bases have a common change-of-coordinates factor that cancels in the ratio. Across 24 single, overlapping and duplicate-column comparisons the worst absolute log ratio difference was below $2\times10^{-9}$ on the station. The largest discrepancy from 4,000-point exposure quadrature was below $8\times10^{-9}$. These are numerical checks. The [blind results](README.md) determine empirical performance.
