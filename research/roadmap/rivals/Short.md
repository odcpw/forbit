# 05 and 17 · When two short trains overlap

An unusually deep eclipse every 70 days could be the coincidence
of ordinary eclipses every 10 and 14 days. The 10-day model alone
predicts neither the added light loss at day 70 nor the dips at days
14, 28, 42 and 56. Those four **separate** dips give a way to test
the second explanation without using the unusually deep event again.

[This check](shortguard.py) can place an extra-depth call on hold.
It leaves the submitted period and the original survey intact.

## Which events distinguish two periods?

Let $P,h,w$ be the submitted long period, epoch and duration. The
[original fit](../joint17/model.py) assigns the shorter interval
$P/n$. For each rival interval $P/m$ shared events satisfy

$$
j/m=k/n,\qquad jn=km
$$

for integer cycle numbers $j,k$. Over one long interval there are
$\gcd(n,m)$ coincidences and $m-\gcd(n,m)$ separate rival events.
If $m$ divides $n$ none are separate. If $n$ divides $m$ every
incumbent event coincides with a rival, so a constant rival depth
cannot single out the long events. Exclude both nested cases.

Try integers $2\le m\le128$ with $P/m\ge4w$. This allows a rival
faster than the 64-divisor limit used to choose the first short
period. Keep centers $c=h+jP/m$ farther than $2w$ from any
incumbent center. These also exclude the long events.

For a same-phase comparison at $c\pm d$, choose the smallest
$\ell\in\{1,\ldots,n\}$ with

$$
d=\ell P/n,\qquad
\frac{P}{m}\left\|\frac{\ell m}{n}\right\|_{\mathbb Z}\ge 2w,
$$

where the norm is distance to the nearest integer. Thus the comparison
times avoid rival eclipses while retaining exactly the same incumbent
phase. The fractional part repeats after $n/\gcd(n,m)$ shifts. One
cycle of $n$ shifts suffices. Skip a rival without a safe shift.

## A contrast that removes periodic structure

Use the positive flux loss in ppm. Define $D(c)$ as the mean over
$[-0.55,0.55)$ minus the average of the means over $[-1.35,-0.70)$
and $[0.70,1.35)$, in units of $w$ about $c$. Require two or more
measurements in each window and all nine windows of a triple in one
quarter, with a $1.5w$ margin from each block edge. For each eligible
rival event compute

$$
C(c)=1.1\left[D(c)-\tfrac12 D(c-d)-\tfrac12 D(c+d)\right].
$$

The factor 1.1 expresses aperture-integrated loss per trial duration.
A box of duration $w$ fully covered by the aperture gives its depth
under uniform sampling. Real eclipse shapes can give different scales.

For identical relative samples the symmetric difference cancels
**any** periodic waveform of period $P/n$, even one multiplied by
an affine function of time. In frequency space its multiplier is
$1-\cos(2\pi f d)$, zero for every harmonic $f=rn/P$. Equivalently,
if the same-phase contrast drifts as a twice differentiable function
$g$ of time, the remaining contribution has magnitude at most
$1.1d^2\sup|g''|/2$ by Taylor's theorem. This motivates the nearest
safe shift. Actual cadence, data gaps, timing drift and shape changes
can break the cancellation.

## Selection, replication and materiality

Under independent equal-variance samples, a single $D$ has variance
$\sigma^2 v$ with $v=1/N_0+1/(4N_-)+1/(4N_+)$ from its center and
flank counts. Within one triple the windows are disjoint. Its scale
factor is $u=1.1\sqrt{v_c+(v_{c-d}+v_{c+d})/4}$. For $N$ usable
triples spanning at least two quarters require $N\ge6$ and compute

$$
Z=\sqrt{2N/\pi}\,\frac{\operatorname{median} C}
{\max(1.4826\operatorname{MAD} C,\hat\sigma\operatorname{median} u)}.
$$

Here MAD is the unscaled median absolute deviation and $\hat\sigma$
uses adjacent differences from the [existing noise estimate](../joint17/model.py).
The dimensionless scale uses the Gaussian large-sample variance
of a median, $1/(4N f(0)^2)=\pi\sigma^2/(2N)$ for zero-centered
normal density $f$. This is a **ranking score**. Different triples
can reuse comparison samples, the train was selected and the stellar
noise can be correlated. The thresholds have no calibrated tail
probability.

1. Select the highest finite $Z$ on quarters through 11, taking the
   smaller divisor in a tie. Require $Z\ge6$ and at least two thirds
   positive contrasts.
2. Test only that divisor on later quarters with the same geometry.
   Require $Z\ge3$ and at least two thirds positive contrasts.
3. In each block, omit each represented quarter in turn. Every
   remaining median must reach half the original fitted excess in
   that block. Keep the original fit fixed throughout this check.

Only a replicated, material rival produces a hold. Insufficient coverage
or a failed condition preserves the previous decision. A hold indicates
that another train could supply appreciable missing light. It cannot
determine the physical source or exclude a real additional dip.

The recorded early and late scores are dimensionless. The early
supported count and selected divisor are integers. A zero divisor
means no supported choice. An unevaluated or unsupported late score
is recorded as zero with replication false.

## Development only

On the [retired sample](../lattice/), we compared direct aperture
contrasts and different same-phase shifts before settling on this
rule. Of 429 accepted calls, 427 had at least one supported early
rival. The rule held 15 tracks, including both controls on anonymous
rows 49, 59 and 99. It held four incorrect faint and two incorrect
strong calls, and three displaced tracks with ambiguous truth.
All 160 correct faint and 241 correct strong calls survived. The
two other [control failures](../lattice/Failures.md) survived too.
These data informed the design and cannot validate its performance.
