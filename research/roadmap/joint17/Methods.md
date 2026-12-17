# 05 and 17 · Can a short clock hide a second dip?

Suppose a star dims every five days. Every sixteenth dip is also close to
a proposed 80-day clock. The other fifteen dips give a reference for
what should happen at day 80. The question is whether **extra light is
missing at those particular times**, allowing the short eclipses to
move and change depth.

[The estimator](model.py) receives only observation time, flux loss in
ppm, quarter, and the proposed long period $P$, epoch $t_0$ and duration
$D$ in days. It tests an additive superposition in observed light.
Dilution, an eclipsing binary with unequal minima, or a systematic
variation tied to the long period can give the same result. The fitted
extra depth is a coefficient of one template. It cannot identify a
second body or measure its radius.

## Choosing the short clock without the long events

Call $t_0+kP$ the **anchors**. In quarters through 11, try each integer
$n$ from 2 to 64 with $P/n \ge 4D$. Measure only centres $t_0+jP/n$
where $n$ does not divide $j$. The windows never touch an anchor.
Use the mean loss within $0.45D$ minus the mean of the two flank means
at distances $0.75D$ to $1.6D$. Each of the three intervals needs at
least two samples in the same quarter.

For $m\ge3$ valid contrasts, trim $\lfloor m/8\rfloor$ at each end and
multiply the remaining mean by $\sqrt m$. Take the largest value, using
the smaller divisor on ties. The count factor rewards explaining more
dips among nested clocks. Trimming keeps a few deep events from
dominating the sum. A rival clock can still win, especially across gaps.

## A local model of the light

Use time $x$ in units of $D$ relative to each centre. A unit trapezoid
has half-width $a=s/2$ and ramp length $b=sr$. Its value is
$T(x)=\max(0,\min(1,(a-|x|)/b))$. Average it over an exposure of width
$e=0.0204336/D$ using the exact piecewise quadratic antiderivative.
The derivative also has a simple form.

$$
H(x)=\frac{1}{e}\int_{x-e/2}^{x+e/2}T(u)\,du,\qquad
H'(x)=\frac{T(x+e/2)-T(x-e/2)}{e}.
$$

Use $\lvert x\rvert<1.7$ with at least two samples on each outer flank
beyond 0.8 and two within 0.45. Discard events spanning quarters.
Fit the shape on early intervening events alone. Remove a separate
line from each event and maximize the inner product with the observed
loss divided by the norm of the detrended template. Try scales
0.9, 1, 1.1 and ramp fractions 0.12, 0.24, 0.36, 0.46.
Freeze $n$ and that shape before using later data. The additional
template $G$ always has scale 1 and ramp fraction 0.20.

Fit each time block separately. A short eclipse shifted by $\delta_j$
has profile $H(x)-\delta_jH'(x)+O(\delta_j^2)$. Project the loss and
both templates off the span of $1,x,H'(x)$ in each event. This removes
an arbitrary local continuum, slope and first-order shift. If the
detrended derivative has squared norm at most $10^{-12}$, drop that
direction. Denote projected quantities by $y_j,h_j,g_j$. Require
both template squared norms above 0.3. Set $g_j=0$ outside anchors
after this check.

## Measuring the part a drifting eclipse cannot reproduce

Let $B_j$ be the weights of linear interpolation between evenly spaced
time knots. Use one segment per full 90 days of event span, capped
at one per three usable intervening events, rounding down. Zero segments
means constant depth. This gives the short eclipse a shared slowly
changing depth $d_j=B_j c$. For positive losses the fitted model is

$$
y_j=h_j B_j c+g_j A+\epsilon_j .
$$

The coefficient $A$ is signed. For fixed event weights $W$ repeated
over the samples, stack $X_j=h_j B_j$ into $X$. Write $g_\perp$ for
the part of the extra signal orthogonal to all allowed short profiles.

$$
g_\perp=g-X(X^\top W X)^+X^\top Wg,\qquad
I=g_\perp^\top Wg_\perp,\qquad
\widehat A=\frac{g_\perp^\top Wy}{I}.
$$

The solve uses the small matrix of weighted products with relative
pseudoinverse cutoff $10^{-10}$. The fitted short depth follows by
regressing $y-g\widehat A$ on $X$. The information fraction
$I/(g^\top Wg)$ measures how much of the extra template survives.
At or below $10^{-8}$ abstain.

For fixed weights and geometry, any nuisance fit changes the data by
$Xv$. Its contribution to the numerator vanishes. Conversely, if
$I=0$, a change in $A$ can be absorbed entirely by the short fit.
The squared distance to the nearest competing short-only fit is $A^2I$
for a noiseless two-component signal. For identical pulse shapes,
constant depth and projected energies $u$ at anchors and $v$ between,
$I=u-u^2/(u+v)=uv/(u+v)$. This recovers the
[earlier common-depth identity](../orbits/Contrast.md). If separate
free depths are allowed for every event, identical shapes give $I=0$.
Any separation therefore depends on the assumed drift and shape family.

## A finite bound on timing leakage

A tangent projection alone only cancels infinitesimal shifts. How much
apparent excess could finite shifts create? Hold the masks, shapes,
weights, and fitted short depths fixed. Define a signed vector per event
$r_j=w_j d_j g_{\perp,j}/I$. For independent shifts
$\lvert\delta_j\rvert\le0.09$, the largest possible increase in the
fitted extra depth is

$$
\sum_j \max_{\delta\in[-0.09,0.09]}
r_j^\top \big[H(x_j-\delta)-H(x_j)\big].
$$

The maximum separates because each event's shift can vary independently.
The residual vector is orthogonal to the projected-away directions,
so raw integrated pulses give the same contrast as projected pulses.
The bound includes sinusoidal motion inside the interval, even with
unknown phase and frequency.

Evaluate each maximum on a grid of spacing $\eta=0.01$. Since $T$ is
$1/b$-Lipschitz, $H'$ is $2/(be)$-Lipschitz. Linear interpolation of
a function with derivative Lipschitz constant $L$ errs by at most
$L\eta^2/8$ between adjacent grid points. This follows by expanding both
endpoints about the evaluation point, cancelling the linear terms and
bounding the weighted quadratic remainders. Add

$$
\frac{2}{be}\frac{\eta^2}{8}\sum_j \lVert r_j\rVert_1
$$

to the sum of grid maxima to get the reported upper bound $U$. This
is conditional on the fitted model. Changing the waveform, fitting
different depths or selecting another divisor can change the bound.
It does not cover the noise or prove that the observed shifts lie in range.

## Weighting and validation decisions

Within each block estimate the cadence noise with the scaled median
absolute deviation of adjacent losses divided by $\sqrt 2$, using
same-quarter separations below 1.1 cadences and a 1 ppm floor. All
MADs here include the factor 1.4826. For each group of events, anchors
and intervening separately, calculate

$$
L_j=h_j^\top h_j,\quad z_j=h_j^\top y_j/L_j,\quad m=\mathrm{median}(z_j),
\quad s=\max(\sigma_{\rm cadence},\mathrm{MAD}(z_j)\sqrt{\mathrm{median}(L_j)}).
$$

Weight event $j$ by $s^{-2}$ times the smaller of 1 and
$2.5s/(\sqrt{L_j}|z_j-m|)$, with full weight at zero deviation.
These are robust working weights. Both groups must span at least two
quarters per block with at least two usable anchors and three intervening
events. Also require 3,000 samples and usable adjacent differences in each
block. Missing support produces no estimate.

For each quarter $q$, let $R_q$ be the weighted inner product of
$g_\perp$ with the joint residuals in that quarter and $l_q$ its share
of $I$. Compute

$$
s_A^2=\frac{1}{I}\max\left(1,
\frac{1}{I}\sum_q\frac{R_q^2}{\max(0.1,1-l_q)}\right),\qquad
Z=\widehat A/s_A .
$$

This allows correlated residuals within quarters to increase the working
error. Few quarters, data-derived weights, the divisor scan and unmodelled
stellar variability all limit calibration. These scores have no assumed
normal tail.

* **Short evidence** requires $m\sqrt{\sum_j L_j}/s$ of at least 4
  at anchors and 6 between, in both blocks. In each block the intervening
  median must be 35% to 180% of the anchor median. At least two thirds
  of intervening estimates must exceed a quarter of the anchor median.
  This checks displaced signals that illuminate only some predicted
  cycles. Large or highly variable companions can fall outside the band.
* **Extra depth** requires short evidence, both $Z$ values at least
  1.25 and their sum divided by $\sqrt 2$ at least 3.5. This combined
  score must also strictly exceed the sum of the two $U/s_A$ values
  divided by $\sqrt 2$. Interpret the score only with the support and
  short-evidence flags. Long-only dips can give very large scores.
* **No extra call** leaves a weaker extra event possible. No rule here
  automatically rejects a candidate. Thresholds were developed using
  synthetic tests and the closed [harmonic cohort](../harmonic/README.md).
  Repeated synthetic injections into one background share the same noise.
  Only fresh blind observations count toward the new test.

The design draws on [finite integration in transit models](https://arxiv.org/abs/1004.3741),
[linear timing perturbations](https://arxiv.org/abs/1710.10930),
[joint transit and nuisance inference](https://doi.org/10.3847/1538-3881/ab8e38)
and [correlated noise in transit searches](https://arxiv.org/abs/astro-ph/0608597).
The timing bound and choices above concern this particular estimator.
