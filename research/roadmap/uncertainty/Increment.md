# What did the new mathematics change?

The expanded period generator can recover signals before any of these
checks run. To isolate the contribution of the three new tests, compare
the previous and current decisions on **the same submitted periods**
for the same 384 hosts. The checks can only withhold calls. An apparent
gain in correct reviews is possible through replacing a bad review,
even though no check can generate a new signal.

## Ordinary benefit and cost

On host $i$, let $B_i$ indicate that at least one ordinary control
triggered under the previous three checks and none triggers under all
six. Let $L_i$ indicate loss of any previously correct faint or strong
recovery in this change. The two can coincide. Report the full table
of $(B_i,L_i)$ and a descriptive balance $X_i=B_i-L_i$. This assigns
equal weight to fully clearing an affected star and losing a correct
recovery on a star. It reflects no assumption about how often these
two classes occur in the sky.

Conditional on the observed light curves, assume independent intervention
draws across stars as in the [previous protocol](../rivals/Methods.md).
Allow arbitrary dependence between versions of a star and different
success probabilities by star. The target is the mean of the expected
balances for these fixed hosts.

Let $K$ be a sum of $N=384$ independent indicators and $\bar p$ the
mean of their probabilities. For $x\le N\bar p-1$,
[Hoeffding's comparison, Theorem 2.1](https://arxiv.org/pdf/1908.10024#page=2)
bounds $\Pr(K\le x)$ from above by the binomial CDF at $(N,\bar p)$.
Invert the bound, retaining the one-count restriction. With
$Q_{a,b}$ the quantile function of the beta distribution, use

$$
U_\alpha(x)=\max\{(x+1)/N,\ Q_{x+1,N-x}(1-\alpha)\}
$$

for $x<N$, and $U_\alpha(N)=1$. If the true mean exceeds this number,
the comparison applies and the binomial tail is at most $\alpha$.
The upper limit increases with $x$, so the chance of such undercoverage
is at most $\alpha$. Apply the same argument to the complement for
a lower limit $D_\alpha(x)=1-U_\alpha(N-x)$.

Let $w$ and $l$ be the number of hosts with $X_i=1$ and $X_i=-1$.
Set $\alpha=0.05/4$. An interval with at least 95% coverage for
the mean expected balance is

$$
[D_\alpha(w)-U_\alpha(l),\quad U_\alpha(w)-D_\alpha(l)].
$$

This uses a union bound, without treating wins and losses as
independent. Separately report the one-sided 97.5% upper limit for
any **remaining** ordinary control call per enrolled host. Missing
controls cannot issue calls and the coverage gate still applies.
These are per-study statements under the intervention model.
No guarantee extends to repeated rounds of method development,
selected catalogues, unobserved targets or discoveries.

## Adverse interventions and overlap

Repeat the [affected-host evidence calculation](../rivals/Methods.md#what-counts-as-a-solved-case)
on stars still affected after the previous checks. Let $C$ count those
fully cleared by the three additional checks and $R$ those remaining.
The descriptive log product is $C\log(1.5)+R\log(0.5)$.
The original gate still uses **all** affected hosts before any checks.

For all 63 nonempty subsets of the six tests, calculate the number of
hosts whose offending calls are all withheld. Average marginal credit
over orders as [before](../rivals/Methods.md#which-test-earned-the-difference).
A set $S$ of predecessors of a particular test occurs with probability
$1/[6\binom{5}{|S|}]$ since position is uniform and subsets of a given
size are equally likely. The [implementation](increment.py) weights
each subset directly. Total credit must equal the fully resolved count.
A subset's performance cannot justify switching policies on this cohort.

## How accurate is the predicted correction?

After the seal, [replay the original generator](timing_calibration.py)
to recover the timing parameters of the simulated short train.
Use all correct expanded faint and strong recoveries **before** any
holds, counting unresolved timing estimates separately. The test
describes detected signals only. Report both track and host counts.
Faint and strong versions of one star share a clock and do not count
as independent trials.

Let $\hat t$ be the submitted center of the last usable short eclipse
in the later block, $D$ the submitted duration, and $t_0$ the closest
center on the injected *linear* ephemeris. The realized center is

$$
t_*=t_0+A\sin(2\pi t_0/C+\phi)
$$

using the simulator's timing amplitude, period and phase.
For both $t=t_0$ and $t=t_*$ the signed errors before and after are
$(\hat t-t)/D$ and $(\hat t-t)/D+\hat\delta$ respectively, where
$\hat\delta$ is the signed extrapolation in the [timing check](Ephemeris.md).
Report medians and 90th percentiles of absolute errors, improvements
and counts within one, two and three propagated timing scales.
Those scales describe a linear model with uncertain coefficients.
The realized timing can also include a displacement the model does
not predict. Neither endpoint changes any vote.

The signed errors join the anonymous labels after forecasting.
They belong to the public result digest. Like the other truth labels,
their generation requires the private operator inputs for verification.
