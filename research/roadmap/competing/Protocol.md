# 05 and 17 · Which period should get the one follow-up?

## Question and stopping rule

Can we recover more weak extra dips by letting the station's six
refined periods compete, while protecting simpler signals and holding
the search and review budgets fixed? This is **one** new selection
rule against the highest box least squares (BLS) signal-to-noise ratio.
The final measurement in both policies is the [same joint fit](../joint17/Methods.md).
It is still experimental. The comparator is a research replay of
station period choice followed by this fit.

Freeze the protocol, code and input commitments before creating the
simulated light curves. Log acquisition progress only. Run the whole
cohort once, publish the forecast digest before joining the answers,
then retain the outcome even on failure. A technical interruption can
be retried with the identical code and inputs. No optional stopping,
replacement hosts, changes to cutoffs or second try with another model.

**All** of the following must hold for the research comparison to pass.

| Prespecified requirement | Limit |
|---|---:|
| Correct faint recoveries gained minus lost, before review ranking | ≥20 of 384 |
| Evidence product against nonpositive mean gain | ≥40 |
| One-sided paired sign tail | ≤0.025 |
| Hosts with completed searches on both pure and varying controls | ≥359 |
| Hosts with an extra call on either control at any accepted clock, new rule | ≤2 |
| Isolated long injections with correct accepted baseline clock | ≥202 |
| Those correct isolated clocks lost under the new rule | ≤4 |
| Extra calls on isolated long trains | No increase |
| Correct 50% additions | No decrease |
| Correct 10% additions retained at 40 review slots per round | Strict increase |
| Total correct 10% and 50% additions retained at that budget | No decrease |
| Off-target reviews at that budget | No increase |
| Previously matched and accepted real reference periods lost | Zero |

A pass supports only this application of the selector to this injection
distribution. It cannot validate a physical companion, change production
rankings, trigger an automatic rejection or authorize outreach. The
[real controls](References.md) lack a large fresh sample of physically
verified eclipsing systems. Report each group's denominator, including
whether there were any baseline matches to preserve.

## Shared search and independent choices

Use the [384 new backgrounds](Enrollment.md), in the committed order.
Repeating groups of eight cover integer divisors 2–4, 5–15, 16–32,
33–64 under fixed and variable timing. Follow the **exact** prior
[scene design](../joint17/Protocol.md#scene-construction) with the
new seed. On each star create seven related tracks with the same data
gaps. The untouched photometry, pure shorter train, 10% and 50%
coincident additions, 8% sinusoidally varying short train, isolated
long train and displaced pair have distinct keyed names. Missing
data count as misses. The extra eclipse is simulated on a separate
diluted light source. No inference about frequency in nature follows.

The operator sends only quality-selected time, PSF flux and error,
aperture flux and quarter. No proposed period, duration, epoch, object
identity or intervention label reaches scoring. Reference and simulated
tracks are interleaved by keyed token. No estimates are shared between
tracks. The operator retains the key separately. As in the earlier study,
identical observation times could reveal related inputs if deliberately
compared. This is procedural blinding, without an independent custodian.

1. Apply the station's observed-series preparation. Require 800 points
   in each block and spans of at least 180 days early and 60 days late.
   Decline tracks with decreasing quarter numbers in the finite,
   positive PSF series, as in the earlier comparison.
   Use the existing 60–300 day CUDA grid and refine all six peaks using
   Astropy on quarters through 11. The station also returns summaries
   for its winner. These summaries are discarded. Only the six early
   fits enter the competition.
2. Policy `peak` takes the first maximum BLS signal-to-noise ratio.
   Policy `cone` uses the [early event contrasts](Methods.md) to
   consider a switch. The [geometry](Geometry.md) explains why rivals
   are allowed to combine. The winner is final before late verification.
3. Run the deployed extended flags once for each policy's choice and
   apply the previous joint diagnostic on the same positive, finite,
   quarter-normalized PSF data. Reuse the result when both choices
   agree. The station repeats the selected peak refinement inside its
   check. Require exact equality to the original refined clock and
   signal-to-noise ratio. There is no fallback after a failed check.

The shared computational limits are one grid search, six candidate
refinements, **one** winner check including the repeated refinement and
one joint measurement per policy. The challenger may compute one shared
early event fit and at most six small nonnegative least squares problems.
This is an algorithmic budget. The selector costs additional CPU time.
Report it separately. Both policies use the same GPU pass and station
lock. No changes to scheduling, hardware settings or search breadth.

The [BLS method](https://arxiv.org/abs/astro-ph/0206099), [Kepler's
iterative search](https://arxiv.org/abs/1812.00103) and [DR25 period
alias checks](https://pmc.ncbi.nlm.nih.gov/articles/PMC7477822/) are
background. This comparison concerns choosing *between* existing
proposals before vetting on later data.

## Counting success

A refined period must be within 0.02% relative error of the nominal
long period. To match the clock, also require the nearest predicted
dips to the first and last nominal centers in the observed span to
fall within half the simulated short duration. An accepted clock has
no station extended flags. This is before catalogue, localization and
human review. No credit for a plausible different multiple.

For a correct faint or strong recovery require a matched accepted clock,
the exact injected divisor, shorter-train evidence and an extra call.
An extra call is actionable in this experiment only at an accepted
clock. For isolated long trains count a matched accepted clock alone.
The pure train has no special long multiple. Its safety check counts
an extra call at **any** accepted clock. Count a host once if either
pure or varying control triggers, including partially evaluated hosts.
Record untouched and displaced-pair activity separately.

Report marginal recovery at proposal, refinement, period, phase,
acceptance and joint-fit stages. Record the best opportunity among six
using only the clock matching definition after unblinding. This is an
upper bound on recovery by reselection. Do not try several late fits
and retrospectively pick a good one.

## Fixed review budget

Use seven rounds, each containing one version of each of the 384
hosts. Rank hosts by an independent keyed hash and take the zero-based
rank modulo seven as rotation. At round $j$ show version
$(j+\mathrm{rotation})\bmod 7$ in the order above. Thus each version
appears once per host over all rounds, and 54 or 55 times per round.
The catalogue panel is outside this queue.

Each policy may use at most 40 slots in a round. This is near the
previous joint fit's 274 accepted extra calls across seven versions,
about 39 per round. Rank only flag-free extra calls by decreasing

$$
\mathrm{score}-\max(3.5,\mathrm{timing\ limit}).
$$

Use the same seven-significant-digit diagnostics from the locked fit,
with the token order for ties. Leave unused slots empty. Count a
retained extra call as off-target on a pure, varying or isolated
long train, or on a faint or strong injection when the clock or
divisor is wrong. Untouched and displaced examples consume real
slots but have no unambiguous extra-depth truth for this metric.
Publish overflow, filled slots and correct faint and strong results.
Repeat at 32 slots as a descriptive stress check only. No conclusions
about absolute survey workload follow from this artificial mix.

## Statistical guarantees and their limits

Condition on the fixed light curves. The random interventions are
independent across hosts under the keyed randomization model. The two
policies and seven versions within one host are deliberately dependent.
Use one paired faint result per host **before** ranking across stars.
Let $X_i=1$ for a new-only recovery, $-1$ for a baseline-only recovery
and zero otherwise. Write their counts as $W,L$ and let $N=384$.

For the nonnegative fixed product $E=1.5^W 0.5^L$, independence and
the arithmetic–geometric mean inequality give

$$
\mathbb E E = \prod_i(1+\mathbb E X_i/2)
\le (1+\bar\mu/2)^N,\qquad
\bar\mu=\frac{1}{N}\sum_i\mathbb E X_i.
$$

Markov's inequality bounds the chance of $E\ge40$ at 0.025 for
$\bar\mu\le0$, even if the strata differ. Invert the same inequality
to get the one-sided lower limit
$\max(-1,2[(E/40)^{1/N}-1])$. The 20 net wins specify a separate
practical minimum of at least five percentage points in the observed
sample. The sign tail is $\Pr(\mathrm{Bin}(W+L,1/2)\ge W)$ under
the stronger assumption of independent fair signs given disagreements.
The two checks use the same evidence.

Under independent heterogeneous Bernoulli events the
[Poisson-binomial comparison, theorem 2.1](https://arxiv.org/pdf/1908.10024#page=2)
bounds sufficiently remote lower tails at the corresponding mean.
For average host risk at least 2%, observing at most two control
harms in 384 has probability at most 0.01687. For at least 3%
absolute risk of losing an isolated correct baseline clock, at most
four losses has probability at most 0.00980. These events are defined
on **all** enrolled hosts. No estimate for the unobserved behavior of
missing targets or future conditional risk follows.

[Exact planning calculation](evidence.py) assumes 10% wins and 2.5%
losses. Sum over $D\sim\mathrm{Bin}(384,0.125)$ disagreements and
$W\mid D\sim\mathrm{Bin}(D,0.8)$. The probability of meeting the
three gain criteria alone is 91.32% in this illustration. Overall
power also depends on the preservation and review requirements.

All criteria are conjunctive. No model is chosen using these data.
The cross-host competition for slots induces dependence, so the
ranked results, reference checks and strata are operational safeguards
or descriptions only. Shared instrument effects, injection assumptions
and changes in the target population limit extrapolation to real stars.
