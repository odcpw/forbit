# Independent stress test of the physical ranking

The [earlier six-policy trial](../design/) suggested that interpreting
an observation mattered more than changing the observation. This time
we hold the [physical model](../design/rivals.py) at revision 03f3c5b.
No coefficients, phase ranges, or cutoffs are fitted on the new queues.

## Questions and limits

Give one review to the highest ranked nominee out of four hosts. A
correct choice requires selecting the injected target with a period
whose drift in 1,400 days is at most half the injected event duration.
Break ties by smallest opaque ID. Empty slots earn no credit. A wrong
period on a target counts toward false reviews. A binary can be worth
observing in its own right. Here it is a control for the narrower
question of recovering an injected transit.

* **Primary.** Compare the physical ranker with the original Kepler
  ranking and with the previous selective ranking on the same first
  TESS visit. All three have identical nominations and clocks. Also
  report the physical ranker with Kepler alone. Remove each competing
  explanation in turn and recompute the relative score. These omissions
  are descriptive and cannot select a replacement model. Their effects
  need not add.
* **Timing.** Compare [clock refinement](Periods.md) with the unchanged
  physical model. Preserve its nominated hosts, exact ranks and winner.
  Refine the reported period only. Score the wrong-period transitions.
* **Generation.** Compare [expanded proposals](Generation.md) with
  the physical model. Only an abstaining host can nominate from the
  extra bank. Use the same checks, follow-up and physical score. Keep
  original periods as potential rivals. Also report expansion with
  refinement as a descriptive combination. The T curve is already
  available to every policy. This is a fixed review budget, with no
  claim of equal compute or equivalent acquisition cost.
* **Calibration.** Estimate correctness of the winning *unmodified*
  physical nomination conditional on the slot being filled. Fit on
  training winners only and seal that model before predicting tests.
  [Calibration requirements](Calibration.md) apply separately. Never
  report the result as the probability of a planet or a novel discovery.

## Independent draws

Use separate random 256-bit seeds for 512 training queues, 1,024 fresh
synthetic queues and 160 fresh injection queues on retained measured
backgrounds. Commit the generator, algorithms, scoring, roster digest
and seed digests before generating data. Bind both full test predictions
before joining either set of labels. Report the cohorts separately.
The generator needs the hidden parameters to make observations. It
passes only two series and five period proposals to the detector.
One operator controls these steps. The commitments detect file changes
and do not prove independent custody.

In the [generator](population.py) targets account for 42%, binaries
13%, blends 12%, first-instrument artifacts 11%, smooth activity
12% and noise controls 10%. Periods range from 3 to 42 days. Clock
variation up to 0.20 duration, broader secondary phases, dilution
and missing centroids complicate the comparison. Nominal strengths
are log-uniform from four to 27 and depths are capped at 3.5%.
Faint means nominal strength at most eight. Weak means the ideal
root sum of squared T signal over reported variance is below three
using surviving timestamps. This diagnostic ignores correlated noise.

For 63% of systems the proposed bank has a nearby clock, a competing
nearby clock and harmonics. For 22% it supplies a half or double
period and distractors. The remaining 15% receive only random proposals.
Incidental matches remain possible. The bank is simulated, independent
of measured flux, and is identical across the original arms.

The synthetic backgrounds use heavy-tailed Student innovations,
short-correlated Gaussian noise, evolving sinusoidal variation,
irregular gaps and segment offsets. The second test adds signals to
real fractional flux without removing existing variability. From
942 previously observed positions, exclude both ends of every pair
within six arcminutes. Take the first 640 remaining object hashes
in lexical order. Sample up to 22 whole seven-day blocks evenly
spaced over the available Kepler blocks and use the first retained
TESS sector. Preserve actual timestamps, errors, segments and gaps.
Do not invent centroid measurements. The true label concerns the
injection only. Other natural signals may exist. These positions
were previously studied and selected for usable data. They cannot
validate sky prevalence or establish an independent discovery.
Common detector noise may correlate backgrounds.

## Decision frozen before scoring

For the synthetic trial use exact one-sided paired sign tests on independent
queues, conditional on discordant outcomes. Require p ≤ 0.01 in each
required comparison. The three questions on the rankings use at most
0.03 familywise by a union bound. The primary question requires success
against **both** comparators. Require at least 32 additional correct
slots for each primary comparison, and a positive net gain for the
timing and generation comparisons. For every required comparison
also require no increases in false reviews, controls reviewed or
wrong periods, and no losses of correct faint or weak selections.
There is no post-selection credit for a larger total number nominated.

Require directional replication on measured backgrounds for each
question, with positive net gain and the same safeguards. Treat this
as a stress test, without attaching independent-sky significance.
A failed gate keeps that method experimental. Calibration is a separate
reliability check and cannot rescue a failure. Even a pass here would
require a disjoint prospective sky test before promotion.
