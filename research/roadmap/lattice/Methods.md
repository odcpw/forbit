# What can a seventh clock change?

Read the [protocol](Protocol.md) for the frozen comparison,
[Generation](Generation.md) for the missing phase search,
[Priority](Priority.md) for the constrained ranking proof and
[Physical](Physical.md) for real short-period controls.

## Period opportunity and verification

[Box least squares](https://arxiv.org/abs/astro-ph/0206099) fits a
recurring step in brightness. Integer aliases are a known problem.
[Kepler DR25](https://arxiv.org/pdf/1710.06758#page=56) checked for
them using secondary and tertiary events. Our narrower question is
whether **one subset** of an eclipse train has additional depth.
A single interval with the wrong phase can look very convincing. A
repeat every 16 cycles at phase 3 selects none of the events at phase
11, although both describe precisely the same period.

For each measured early train, the number of masks before coverage
cuts is at most $\sum_{n=2}^{64} n=2079$. Let $N$ be the usable event
count, $D$ the number of allowed moduli, $M$ the number of supported
masks and $r$ the drift rank. Each event contributes to $D$ bins.
After the common drift fit the bulk reductions cost
$O(NDr+Mr)$, followed by an $O(M\log M)$ sort and at most $M$ exact
one-mask evaluations at $O(Nr)$ each. The upper-bound stopping rule in
[Generation](Generation.md) preserves the maximum. No new survey grid
or independent BLS optimization per mask is necessary. A drift fit,
short train and phase inferred from a winning peak can all be wrong.
Testing at most one extra choice on later quarters limits selection
on those quarters. It cannot make the early search significance exact.

On the original six proposals, rerun the chosen Astropy fit inside
the station check and require exact reproduction. On a new clock
$(P,h,d)$, use early observations from the same station preparation.
Let $I$ contain points at wrapped distance **less than** $d/2$ from
the nearest $h+jP$ and $O$ the rest. For $w_i=1/\sigma_i^2$ define
$W_A=\sum_{i\in A}w_i$ and $\bar f_A=\sum_{i\in A}w_if_i/W_A$.
The model is a free baseline minus a dip on $I$. The two group means
minimize weighted squared error independently. Thus

$$
\widehat\delta=\bar f_O-\bar f_I,\qquad
Z_{\rm box}=\frac{\widehat\delta}{\sqrt{1/W_I+1/W_O}}.
$$

Under independent errors with the specified variances the denominator
is the standard deviation of the contrast. With an empty group use zero
support. These are working weights. Use the fixed box statistic for
the new clock, with no local phase fit. The original six use the
station's binned, optimized BLS statistic. A seventh clock changes both
the available choice and this aspect of scoring.

[The scorer](experiment.py) supplies the fixed fit and block summaries
to a local copy of the pinned station function. Its flag logic is
unchanged. The original global namespace is untouched. Run the
[earlier two-block model](../joint17/Methods.md) using positive finite
quarter-normalized PSF measurements, including deep events omitted
from the station proposal inputs. The model infers the divisor again.
A generated integer alone never receives recovery credit. Real-period
agreement is reported separately for any assigned divisor, short-train
support, passage of station flags and their intersection.

## Which change earned a review?

For a given count let $A,B,C,D$ denote cone with margin, cone with
limited swaps, expanded with margin and expanded with limited swaps.
At identical per-round occupancy, define

$$
G=\frac{C-A+D-B}{2},\qquad
R=\frac{B-A+D-C}{2},\qquad
J=D-C-B+A.
$$

$G$ averages the generation effect over both orders and $R$ averages
the priority effect over both selectors. Adding gives exactly $D-A$.
The interaction $J$ tells us whether one change works differently
in the presence of the other. These are finite-sample differences,
possibly half-integers. Neither contribution is an additional detection.
In particular, if $F,S,O,U$ count correct faint, correct strong,
off-target and unlabelled reviews, then

$$
\Delta F+\Delta S+\Delta O+\Delta U=0
$$

at equal occupancy. Combining faint and strong gains can only come
from reducing off-target or unlabelled reviews. An unlabelled star could
contain a genuine signal. Report both categories.

The same star appears seven times. Delete one entire host at a time
and recompute eligibility, common fill, swap budget and selection with
the remaining hosts' original rotations and tie order. Report the
minimum and maximum combined-policy differences over all 384 deletions.
If the range includes zero, the strict advantage can disappear or
reverse on removing one star. This diagnostic is neither a confidence
interval nor a resampling estimate of independent trials.

## Evidence before the queue

Only the paired, pre-ranking faint result has a primary gain test.
The inferential unit is the star. While the actual light curves are
fixed, assume independent intervention draws between hosts under the
keyed randomization model. Allow different background noise,
period-ratio strata and success probabilities. Write
$X_i=1,-1,0$ for an expanded-only recovery, cone-only recovery or tie.
Let $W,L$ be wins and losses, $\mu_i=\mathbb E X_i$ and $H=384$.

For any fixed $0<\lambda<1$, independence and concavity of the
logarithm give

$$
\mathbb E\prod_i(1+\lambda X_i)=\prod_i(1+\lambda\mu_i)
\le(1+\lambda\bar\mu)^H.
$$

Keep the previous $\lambda=1/2$ and threshold 40. At nonpositive
mean gain the chance of reaching $E=1.5^W 0.5^L\ge40$ is at most
$1/40$ by Markov's inequality. Inverting the same bound gives the
one-sided 97.5% lower limit
$\max(-1,2[(E/40)^{1/H}-1])$. The sign tail uses a stronger fair-sign
assumption conditional on disagreements. The two checks share evidence.
The practical gain and missing-clock minima prevent a small benefit or
mere reselection from answering the study question.

For the two absolute safety budgets, assume independent Bernoulli
indicators between hosts. The [Poisson-binomial lower-tail comparison,
theorem 2.1](https://arxiv.org/pdf/1908.10024#page=2) applies for
$k\le H\bar p-1$. Under average harm at least 2%, observing at most
two harms has probability at most 0.01687. At average loss of an
isolated correct clock of at least 3%, observing at most four losses
has probability at most 0.00980. The boundary tails in the report are
ordinary binomial CDFs. Treat these as upper bounds for heterogeneous
probabilities only in the stated range. The denominator is all enrolled
hosts, including missing data. This cannot establish safety conditional
on a successful baseline detection.

All thresholds apply to one fixed challenger on this draw. Different
experiments elsewhere on the roadmap do not share a family-wide error
guarantee. The queue constraints and real-period checks are safeguards.
A known binary period provides no label for the additional dip.

## What can be verified publicly?

[The input receipt](custody.py) binds membership and an anonymous
mapping from rotation, role, ratio and timing to token rank. The
[forecast seal](cards.py) binds a second digest of the anonymous
decisions in token order, independent of those assignments. The public
recount reconstructs both digests, checks the six-way selector and
switch conditions and reorders all queues. It verifies the published
join against a separate post-reveal digest. Private input hashes also
cover the original clocks, observations and answers. Without them,
a reader cannot independently check the photometry, the true-period
comparisons or whether the operator maintained blinding. A public
recount verifies the published analysis conditional on that join.
