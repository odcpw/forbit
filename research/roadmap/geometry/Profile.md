# Does the extra dip survive a different primary eclipse?

The [retired trial](../detuning/) found 160 asymmetric profiles when
given the clock, against 17 aligned flags from the blind pipeline.
The [new fit](profile.py) examines both parities at several possible
periods. It asks whether one side of one parity has a *repeating*
loss of light that survives a change to the binary model. A flag says
nothing about the number or identity of physical sources.

## Choose the clock using the early quarters

For submitted period $P$, epoch $h$ and duration $D$, collect windows
within $3.2D$ of $h+jP$ for half-integer and integer $j$. Use periods
60–300 days and durations 0.05–0.61 days. Require at least three samples each
within $0.54D$ and on each flank beyond $1.8D$, all in one quarter.
The noise floor $\sigma$ is the larger of one ppm and the scaled median
absolute deviation of within-window differences no further than
1.1 exposure times apart, divided by $\sqrt 2$.

Remove a separate line in each window. On each parity the median
central sum divided by the square root of its sample count must reach
$2.5\sigma$. Profile a common trapezoid with ingress fraction 0.25.
For the event at $j$, use trial displacement and width

$$
 D\left[u+v(j-\bar j)/R\right],\qquad Dw,\qquad R=\max j-\min j .
$$

Take the inner product with the detrended data divided by the norm
of the detrended template, flooring squared norm at 0.1. Maximize
the weaker of the two parity medians. Start with $u$ from −0.36 to
0.36 by 0.18, $v$ from −0.3 to 0.3 by 0.3 and $w$ from 0.7 to
1.6 by 0.3. Refine twice on adjacent points at 40% and 15% of those
original spacings. Only this step uses unaveraged templates.
The resulting long period is $P'=P+Dv/R$ and the epoch of the
selected parity $b$ is $h'=h+D(u-v\bar j/R)+bP'/2$.
That epoch tracks the main dip. The putative shoulder is displaced from it.

## Separate the pulse from local timing and stellar variability

For each event at the refined geometry, form a separate nuisance
matrix $B$. Include a quadratic smooth background, the [exposure-averaged
main pulse](../joint17/model.py), its timing derivative and a width
derivative from ±5% perturbations. Local depth, slope, curvature,
timing and width errors can thus absorb apparent signal. Discard
events with singular value ratio at most $10^{-6}$. On each parity
require three quarters, median main amplitude at least $2\sigma$
and positive amplitudes in 75% of events.

For each shoulder template $g$ with ingress fraction 0.25, let $U$ span the columns of
$B$ with orthonormal columns. In each event compute

$$
 r=g-UU^\top g,\quad E=r^\top r,\quad
 f=E/(g^\top g),\quad \hat a=r^\top y/E.
$$

Minimizing $\|y-Bc-ag\|^2$ first over $c$ leaves a quadratic in $a$
with curvature $2E$. For a fixed design and independent Gaussian noise
of variance $\sigma^2$, the conditional information is $E/\sigma^2$.
The fraction $f$ measures information retained after fitting nuisances.
Require $E>0.3$ and $f>0.2$ for the chosen template **and its reflection**
in the same event. Report the median retained fraction on the selected
parity. This local calculation cannot prove global identifiability.
Co-centered mixtures can remain [indistinguishable](../detuning/Ratio.md).

Compare signed offsets of 0.55, 0.68, 0.81, 0.96 and 1.15 refined
durations, each with relative widths 0.36, 0.54 and 0.75, on either
parity. Let $A$ be median shoulder amplitude on the selected parity,
$M$ median main amplitude across both usable parities, and $K$ the
number of distinct quarters on the selected parity. Require three
usable quarters per parity, $M>2\sigma$, and rank by

$$
 Z=\frac{A\sqrt{2K/\pi}}{\max(1.4826\,\mathrm{MAD}(\hat a),
 \sigma/\sqrt{\mathrm{median}(E)})}.
$$

Here MAD is unscaled. Require $Z\ge4.5$ on early data,
$0.16\le A/M\le1.1$, and at least 70% of quarter medians above $0.4A$.
Median amplitude on the reflected side and on the other parity at
the same offset must each stay below $0.45A$. Using the quarter
count limits the credit for nearby repeats. It does not decorrelate
the errors. Structured stellar activity can still mimic the profile.
The score has no calibrated tail interpretation after selection.

## Challenge the best early geometry

Keep only the highest qualifying score at a submitted clock. Two
checks can remove it without substituting another template.

* Check for omitted eclipses at intermediate cycles of $P'/(2n)$
  for $n=2$ through 32, stopping at spacing below 3.2 refined widths.
  At omitted cycles compare the central mean within 0.33 widths to
  the mean of the flanks from 0.8 to 1.4 widths. Each band needs two
  samples within one common quarter. Veto with at least eight cycles,
  80% positive contrasts and median contrast at least $2\sigma$ and
  one quarter of the median main depth over events with any usable
  template.
* Let the selected parity have its own symmetric eclipse. On those
  events maximize median matched score after fitting separate quadratic
  backgrounds. Scan center offsets −0.4 to 0.4 by 0.1, widths 0.6,
  0.8, 1, 1.25, 1.5, 1.8, 2.2 and ingress fractions 0.16, 0.26, 0.40.
  Refine once with neighboring steps 0.04, 0.1 and 0.07. Project the
  **same** shoulder against these new nuisance directions. Require
  $Z\ge2.5$, $A/M\ge0.12$ and at least 65% of quarter medians above
  $0.4A$ under this more flexible explanation.

Freeze all choices through quarter 11. Compare eligible clocks using
only the first early score. On the selected clock, require the same
two profile tests on later observations, with the first threshold
reduced to 3 and the late relative amplitude between 0.4 and 2.5
times the early value. Never replace a failed late choice.
Both profile checks use the same data and are dependent.

## Development checks

In 60 paired synthetic cases with correlated noise, all 60 displaced
dips repeated. Before the independent parity fit, a wider primary
produced four spurious flags and a symmetric primary shifted by
0.15 durations produced 33. The independent fit removed all 37.
A simple alternating train, equal-depth eclipses, slow timing
variation and an extra train at half the short period also gave
zero flags. These examples influenced the design. The noise was
an autoregression with coefficient 0.83 plus a sinusoid. All
early shoulder choices were unchanged when late samples were
withheld. A separate 300-case sparse, flat and noise-only check
returned no nominations.

On the retired [drifting comparison](../detuning/) there were 372
searchable versions per shape arm. Testing every submitted proposal,
then its half and double if within bounds, gave early nominations on
302 displaced cases and three coincident ones. The selected late check
flagged 257 displaced and zero coincident cases. All 257 flagged clocks
matched the planted period and the centers of the first and last
nominal events. Average wall time was about 5.3 milliseconds per
proposal on this local replay including rejections. This is development
evidence and cannot authorize any change to the survey.
