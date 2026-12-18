# How the evidence was combined

This is a retrospective synthesis at the level of individual backgrounds,
with separate analyses for distinct scientific questions. It cannot
change any original decision, including the [detuning rule against
pooling for its verdict](../roadmap/detuning/Protocol.md). No method is
chosen by a combined significance test.

## Which comparisons travel across studies?

The [round-by-round review](Archive.md) and [roadmap register](Scope.md)
cover the broader program. The numerical analysis deliberately includes
only contrasts that kept the same intervention and meaningful comparator.
Within each study compare methods applied to the **same** host. A second
copy of the light curve, a second instrument, another forecast and a
leave-one-group-out calculation do not create independent discoveries.

| Contrast | Inputs used | Why keep it separate? |
|---|---|---|
| Guarded measurement versus separated events, periods supplied | [CoRoT](../round-six/transit/result.json), [TESS](../round-eight/transfer/result.json) | Different exposures, targets and sampling. Show the individual effects and an equal-size descriptive average for this fixed mix. |
| Activity filter versus the same joint period search | [Northern](../round-nine/trial/result.json) and [southern](../round-ten/trial/result.json) TESS | The northern activity arm informed the southern comparison. The latter was a prospective replication. The sum describes observed costs. |
| Expanded period and phase search versus the same six-period selector | [Lattice](../roadmap/lattice/), [rivals](../roadmap/rivals/), [uncertainty](../roadmap/uncertainty/), [detuning](../roadmap/detuning/) and [geometry](../roadmap/geometry/) | Reconstruct both before later holds. The [prior six-period study](../roadmap/competing/) compared two ways to choose from six and cannot enter this estimate. |
| Checks after period selection | Only cohorts containing both sets of predictions | Three initial checks start with rivals. The physical, timing and coverage checks start with uncertainty. Reconstructing a subset after seeing results is an ablation, not a new validation. |
| Shape of the displaced dip | [Geometry](../roadmap/geometry/) alone | Development on detuning makes the earlier sample ineligible for confirmation. The new profile also changes how many clocks can enter the test. |

For early TESS and CoRoT estimates, [combine.py](combine.py) sums the
seven **nonoverlapping** observing groups per study and verifies totals
against the full-sample records. None of the seven overlapping omission
analyses is an additional group. The two northern and southern TESS
pre-admission lists of 1,225 had zero shared TICs in an operator check.
Records from different missions are never added up as unique discoveries.

## Kepler endpoints

Each Kepler panel has 384 enrolled hosts, balanced across four bands
of the number of short cycles per long orbit and two timing regimes.
Those strata have artificial weights. The same [generator](../roadmap/joint17/inject.py)
creates faint and strong additions at 10% and 50% of the main depth.
An accepted correct addition must pass the station checks, show the
repeated short signal and excess, and match the divisor, period and
both endpoint phases. Use the sealed choices. Missing observations and
failed fits remain in the denominator. Unmeasured versions cannot trigger
a review, so a low alert count alone can hide lost coverage.

Count ordinary alerts once per host across pure and variable versions.
Count stress alerts once across alternating eclipses, overlapping trains
and oscillation. The additional drifting controls form a different test
and stay separate. In the JSON, a win means that an indicator switched
from zero to one. That is favorable for recovery and adverse for alerts.

The label `six` refers to selecting from six **periods**. The label
`all_six` means the expanded search followed by six **checks**.
`physical` retains the first three checks plus the physical fit.
Use the original forecast fields before the later experimental release
of timing holds. Count each successful faint switch according to the
best available match in the original six. Missing period takes precedence
over missing phase, then a correct option left unselected. This is a
necessary-opportunity audit. It cannot identify the unique cause of a miss.

The attrition counts assign each faint case to its **first** unmet
requirement, from missing data through period, phase, early selection,
station checks and confirmation of the shorter period plus excess.
A phase counts as available only if the first and last nominal centers
both agree to within half a duration at a period within 0.02% of truth.
The expanded set contains the six and at most one added choice. A
different selection among existing periods can help only when the
correct option was already present. Failure at a later stage can still
erase that gain.

For the displaced-dip analysis alone, first distinguish an absent
nomination from a nomination on an incorrect clock. Among aligned
nominations count incomplete late measurements, late rejection and
success separately. The median residual template information on
successes is descriptive and conditional on selection.

Review comparisons use the published occupied slots at caps 40 and 32 in each
of seven rotations, with the same [limited replacement rule](../roadmap/lattice/Priority.md).
`shared` compares period generation and ranking before extra holds.
`paired_six` also compares the same expanded ranking after all six checks.
These are slot totals. Several versions can reuse the same star. Neither
a slot nor an unlabelled review is a confirmed object. No independent
binomial interval is attached to review slots.

## Uncertainty and dependence

For $N$ matched stars define $X_i=B_i-A_i$ for the binary outcome of
interest. Let $W$ count +1 and $L$ count −1. The estimated change is
$(W-L)/N$. Hosts with no change still count. Percentage points are this
quantity times 100. The main estimate gives equal weight to each enrolled
star. All Kepler cohorts have the same size. Repeating with each cohort
omitted checks dependence on any one cohort.

For the displayed intervals, condition on the observed backgrounds
and assume independent randomized interventions across hosts.
Within a host allow arbitrary dependence. Use the [paired construction](../roadmap/uncertainty/Increment.md)
based on [Hoeffding's binomial comparison](https://arxiv.org/pdf/1908.10024#page=2).
For $0\le x<N$ set

$$
U(x)=\max\left\{(x+1)/N, Q_{x+1,N-x}(1-0.05/4)\right\},\qquad U(N)=1,
$$

where $Q$ is a beta quantile. Put $D(x)=1-U(N-x)$. The conservative
95% interval is $[D(W)-U(L),U(W)-D(L)]$. The one-count restriction
keeps the comparison in its valid tail. A union bound over four endpoints
avoids assuming independence between wins and losses. The bounds refer
to a fixed contrast and fixed backgrounds. They do not simultaneously
cover all the endpoints inspected, adaptive method development or future
stellar populations.

As a sensitivity analysis for faint Kepler recovery only, use a
random-effects model. In cohort $s$ with $n_s$ stars, the paired effect
is $d_s=(W_s-L_s)/n_s$. Its estimated sampling variance is

$$
v_s=\frac{(W_s+L_s)/n_s-d_s^2}{n_s-1}.
$$

This follows from $X_i^2$ being one exactly at a discordance. Write
$a_s=1/v_s$, let $d_a$ be the mean weighted by $a_s$, and compute
$Q=\sum a_s(d_s-d_a)^2$. Estimate between-cohort variance by the
DerSimonian–Laird moment estimator

$$
\widehat{\tau}^2=\max\left(0,\frac{Q-(k-1)}
{\sum a_s-\sum a_s^2/\sum a_s}\right).
$$

Use weights $w_s=1/(v_s+\widehat{\tau}^2)$ and weighted mean $d_w$.
Following the [modified Knapp–Hartung approach](https://arxiv.org/pdf/1508.01227#page=3),
take $q=\max(1,\sum w_s(d_s-d_w)^2/(k-1))$ and report
$d_w\pm t_{k-1,0.975}\sqrt{q/\sum w_s}$. This is an approximate
sensitivity analysis with only five cohorts, all sharing a telescope,
generator and research process. We do not fit it to rare alerts with
zero-variance cells or to a pair of heterogeneous missions.

## Planning a new validation

For zero flags among $N$ independent negatives, the probability of that
outcome is at most $(1-\bar p)^N$ for mean flag probability $\bar p$,
by the arithmetic–geometric mean inequality. A one-sided 97.5% upper
limit is $1-0.025^{1/N}$. With 384 this is about 0.96%. Even zero
flags would require 3,688 independent negatives to push this bound
below 0.1%. This is an example precision target, not a proposed new
production rule. Repeated versions of one star do not buy that sample size.

For an incremental test, count remaining opportunities. Under the
[paired evidence rule](../roadmap/geometry/Protocol.md), $W$ wins and
$L$ losses produce $1.5^W 0.5^L$. At threshold 40 the minimum number
of wins is $\lceil(\log 40+L\log 2)/\log 1.5\rceil$. A challenger
that can only remove two remaining errors has no path to this threshold.
Plan an enriched challenge sample using retired data first. Estimate
ordinary burden separately on a representative sample. Freeze the
selection procedure before looking at the next outcomes.

### How many Kepler positions are left?

**At most 3,510 under the following cuts.** This is a planning count
at 14:25:28 UTC on 18 December 2026. No fresh photometry, search scores
or recovery labels entered the calculation.

Start with the station's 331,315 catalogue entries. Use magnitudes
11–15, at least 15 listed quarters and an empty planet list, as in
[the previous enrollment](../roadmap/joint17/enroll.py). Exclude
known prior uses, including screens, trials, attempted jobs, follow-up
records, earlier panels, the twelve NASA examples and the archived
Kepler binary catalogue. This leaves 18,088. Keep only positions more
than 60 arcseconds from all recorded exclusions with positions and
the older field list. Of the remaining 4,003, require that same
separation between every two positions selected.

Each pair of letters below marks a conflict within one connected
group. For example, AB AC allows B and C together. Different groups
have no conflicts. Every group has at most five positions, so trying
every subset verifies the maximum.

| Conflicting pairs | Groups | Positions per group | Most usable per group |
|---|---:|---:|---:|
| None | 3,042 | 1 | 1 |
| AB | 359 | 2 | 1 |
| AB AC | 27 | 3 | 2 |
| AB AC BC | 43 | 3 | 1 |
| AB AC BD | 2 | 4 | 2 |
| AB AC AD BC BD | 1 | 4 | 2 |
| AB AC AD BC BD CD | 4 | 4 | 1 |
| AB AC AD BC DE | 1 | 5 | 2 |

The 3,042 completely isolated positions include 2,426 on-target,
460 off-target and 99 binary targets on [NASA's injection lists](https://exoplanetarchive.ipac.caltech.edu/docs/KeplerSimulated.html).
Another 57 are outside those lists. Membership alone cannot establish
usable files, detectable periods or true negatives. At 180 arcseconds
from both earlier observations and each other the maximum falls to 16.

Even treating all 3,510 as independent negatives with zero alerts
would give a one-sided 97.5% upper limit of **0.105%**. This rules
out the 0.1% precision example above on this pool alone. It does
not rule out a paired recovery study. Plan that study separately.
Do not spend new targets to estimate a rate the sample cannot resolve.

Two calculations using unit vectors and angular distances agreed
on eligibility. The table permits an arithmetic check. Verifying
membership requires the private metadata snapshot
(`SHA-256 9ef99dfd5ad738772bb6bbb35b91454df40ee31467deef9456f8fb0600f14481`).
Survey history can change after this snapshot. Unrecorded exposures,
shared detector effects and distant copies can reduce independence.

### Which follow-up could change the answer?

A useful connection between [orbital ambiguity](../roadmap/orbits/Contrast.md)
and the [new profile](../roadmap/geometry/Profile.md) is that both
measure a difference **after** fitting away what a rival can explain.
This suggests a design calculation for a later visit, before acquiring
its flux. This calculation is a proposal and has no vote in any study.

For two fixed predicted signals at the actual exposure times, take their
difference $d$. Let $B$ contain nuisance directions such as changes in
the local baseline, and let $C$ be a positive definite working covariance.
Whiten both with $L$ satisfying $L^\top L=C^{-1}$. If $U$ has orthonormal
columns spanning $LB$, the squared separation left after fitting is

$$
D^2=\min_b\|L(d-Bb)\|^2=\|(I-UU^\top)Ld\|^2 .
$$

With two simple Gaussian predictions of equal covariance and equal
prior weight in this projected space, the best forced decision has
mean error $\Phi(-D/2)$. Project onto the unit difference. The means
are $D$ apart, both projected variances are one, and the midpoint gives
that error. At $D=0$ no information survives. Allowing abstention
changes the loss. A 5% target in this idealization needs $D$ at least
3.29. This is **not** a survey detection threshold.

For two alternating depths and an unknown common depth, the squared
separation in independent unit noise reduces to $(p-s)^2 A B/(A+B)$
with $A,B$ the two total exposure weights. With no exposure to one
type, separation vanishes. For a shoulder of amplitude $a$ against
a fixed symmetric fit in white noise, the same expression in projected
coordinates is $a^2 E/\sigma^2$ with $E$ from the profile. Sampling the
same primary minimum again can contribute very little in either case.

For planning, test several plausible timings, dilutions and outages.
A single admissible indistinguishable pair rules out a uniform guarantee
for a forced decision. Large distances on a finite grid cannot prove one.
Use [measured recovery in the proposed windows](../roadmap/independent17/)
and include competing sources before spending a visit. The covariance,
rivals, priors and real observing gaps all need independent validation.
