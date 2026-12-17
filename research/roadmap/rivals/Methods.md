# What could produce the same apparent extra dip?

A repeating eclipse every $P/n$ days can appear particularly deep
once per $P$. Before deciding that another long-period source is
needed, ask what else the light curve predicts at those same times.

* [Separate rival events](Short.md) isolate a shorter period that
  overlaps the incumbent only occasionally. A symmetric difference
  compares the same incumbent phase at three times.
* [Parity contrasts](Parity.md) test whether the apparent extra dip
  is a primary eclipse recurring among shallower secondary eclipses.
  At $n=2$ and equal shapes the two explanations are exactly
  indistinguishable by depths. The check abstains.
* [Oscillation prediction](Background.md) learns frequencies away
  from the eclipse windows. The late observations can determine local
  amplitudes outside the windows, never which frequencies to try.

These checks use the same underlying measurements. An agreement
between two of them cannot be treated as independent evidence.
The formulae below define a separate test on randomly created
interventions across stars.

## Three ways to fool a search

Each of the 384 newly drawn stars has three additional versions. All
retain the original timestamps, measurement errors, quality selection
and gaps. Each intervention uses a separate keyed random stream.
[Simulation code](challenges.py) calls the [previous exposure and limb
integration](../joint17/inject.py). Flux loss multiplies both PSF and
aperture values. No orbital information reaches the detection code.

Use a reference interval $P$ uniform on 61–100 days, epoch $h$ uniform
within a cycle, width $d$ uniform on 0.085–0.14 days, and depth $D$
log-uniform on 0.002–0.016. For each short train, draw radius ratio
0.25–0.30, impact parameter 0–0.60, and quadratic limb coefficients
0.20–0.50 and 0.05–0.25. The original timing assignment by star
specifies fixed or sinusoidally varying centers, with random phase,
cycle 200–900 days and amplitudes up to 8% of the width. These are
deliberate stress cases, not a distribution of orbits in nature.

**Alternating eclipses.** Draw an even $n$ uniformly from 4 through
64. The interval between consecutive dips is $P/n$ and the full
binary period is $2P/n$. Scale odd dips by a single uniform factor
0.40–0.90. Common shape, widths and timing variations restrict this
test to a simple depth asymmetry. In particular, this does not model
a general eccentric binary.

**Two overlapping trains.** Draw $n$ uniformly from 5 through 64,
then $m$ uniformly from 5 through 80 subject to $\gcd(n,m)=1$.
Use the two short periods

$$
s_1=P/n,\qquad s_2=(P/m)(1+\epsilon),\qquad
\epsilon\sim U(-0.20,0.20)d/(1500\,\mathrm{days}).
$$

With exact alignment the two overlap at intervals $P$ since
$jn=km$ first occurs for positive indices $j=m,k=n$. A true
long-period pulse could imitate that overlap. Only the other events
distinguish the two shorter trains. Small detuning allows up to
0.20 widths of accumulated displacement in 1,500 days. Also vary
the second epoch by up to 0.10 widths, width by a factor 0.85–1.15
and depth by 0.35–1.00. Check that the required dilution fractions
sum to at most one. This is a superposition, with no third train.

**A coherent variation.** Use $s=P/n$ with $n$ uniform from 5 to 64.
Choose $K$ by rounding $P/U(2d,4d)$ to an integer and increasing it
by one if divisible by $n$. Draw the frequency
$f=K/P+U(-0.08,0.08)/(1500\,\mathrm{days})$. Add a sinusoidal flux
loss with phase offset $\phi$ uniform from $-0.35$ to $0.35$ radians,
amplitude $A$ uniform from $0.18D$ to $0.60D$ and integration time
$\tau$ equal to the nominal cadence,

$$
A\frac{\sin(\pi f\tau)}{\pi f\tau}
\cos(2\pi f(t-h)+\phi).
$$

At zero detuning the mean of the complex phase factors over $n$ short
events equals zero by the geometric series, yet at each long event the
factor is one. This constructs a difficult near-resonance. It cannot
represent all kinds of correlated stellar noise.

All three examples can contain interesting astrophysics. A call for
an **extra** source is the specific error under study. Keep the
prespecified label even if real variability was already present.
For diagnostics only, compare the reconstructed short interval to
each simulated period within 0.02%.

## What counts as a solved case?

Among the three stress tracks on host $i$, let $A_i$ contain every
accepted extra call from the unguarded expanded search. A host is
affected if $A_i$ is nonempty. It is cleared only when **every**
offending call receives a hold. Any surviving call leaves it unresolved.
Define $X_i=1$ for cleared, $-1$ for unresolved, zero for unaffected.
Let $C,R$ be the counts of cleared and unresolved hosts.

Write $p_i$ for the chance of an affected host and $q_i$ for the
conditional chance of clearing that host, with $p_i q_i=0$ when
$p_i=0$. Then

$$
\sum_i \mathbb E X_i = 2\sum_i p_i q_i-\sum_i p_i.
$$

The target is **affected-probability weighted**. Under the null that
the expected number cleared is at most half the expected number
affected, this sum is nonpositive. Condition on the observed
photometry and assume independent keyed draws between hosts.
Nothing requires independence between interventions on one host.
For the prespecified stake $1/2$,

$$
E=1.5^C\,0.5^R,\qquad
\mathbb E E=\prod_i(1+\mathbb E X_i/2)
\le\left(1+\frac{\sum_i\mathbb E X_i}{2H}\right)^H\le1
$$

by the arithmetic–geometric mean inequality with $H=384$.
Markov's inequality bounds the chance of $E\ge40$ by 0.025.
This is stricter than counting prevented individual reviews and
cannot pass on an empty challenge. Even ten affected stars would
need ten complete clearances at this threshold.
The same [paired method](../lattice/Methods.md#evidence-before-the-queue)
measures the original faint gain. These tests use related data.
We require all conditions, without multiplying their strengths or
claiming a project-wide error rate across successive studies.

A harmful hold means losing at least one previously correct expanded
faint or strong recovery. Count the union once per enrolled host.
The previous [Poisson-binomial comparison](https://arxiv.org/pdf/1908.10024#page=2)
at 3% mean risk bounds the chance of four or fewer losses among 384
by 0.00980 under the same independence assumption. It concerns an
absolute loss per host. Safety among only successful detections
would require a different denominator. Failure to recover the
underlying signal in the first place contributes no new hold loss.

## Which test earned the difference?

For each set of tests $S$ let $v(S)$ be the number of affected
hosts whose calls are all held by at least one test in $S$. Compute
all seven nonempty subsets. For each of six possible orders $\pi$,
add the tests one by one. Give test $a$ its marginal contribution,

$$
\phi_a=\frac{1}{6}\sum_\pi
\left[v(S_{\pi,a}\cup\{a\})-v(S_{\pi,a})\right],
$$

where $S_{\pi,a}$ precedes $a$ in the order. Every ordering telescopes
from zero to the same number of cleared hosts. The three Shapley
contributions therefore sum to the total even when a host needs two
different tests, or several tests hold the same track. The
[comparison](compare.py) also reports each subset's actual count.
This attribution describes this suite of alternatives only.

The review comparison separately uses [exact equal
occupancy](../lattice/Methods.md#which-change-earned-a-review).
Before computing the two policies' actions, project even identical
periods onto two separate decisions. Apply a hold to the expanded
decision only. Rerank after eligibility changes. Preserve the full
unfiltered queue for comparison. Removing one host at a time removes
all seven of its original tracks and recomputes the common limit and
the allowed number of priority changes. These deletion ranges are
sensitivity checks. They have no confidence-level interpretation.
