# Can a second instrument earn its review slot?

Freeze this synthetic challenge separately from both detectors. It
tests choosing among proposed clocks at the same review capacity. It
cannot establish sky performance, candidate generation, astrophysical
identity or novelty. A win can justify an independent real-data test
only. No telescope data or reserved stellar backgrounds enter this draw.

## What the detector gets

There are 2,048 independent synthetic systems. For each one, both
methods get the same five proposed periods and the first light curve.
Only the joint method can use the second. Simulate a shortlist directly
by drawing a period, its half and double, a nearby rival and a log-uniform
distractor. Shuffle and use an independent stream to select one uniformly
as the nominal clock, even on controls. Add an unknown linear drift of
up to 0.35 event widths over 1,400 days. The shortlist does not come
from a search of the flux. Its completeness favours both methods.

Each stream contains instrument tag, common time in days, fractional
flux with negative dips, nominal white uncertainty, integer window
index and two centroid offsets in noise units. K samples fifteen short
windows over roughly 1,300 days. T samples one to three later visits
beginning after day 3,400. The compressed schedules, independent gaps,
roughly half-hour exposures, red and white noise, slow modulation,
occasional excursions and changes in apparent depth are stylized.
There is no calibration to the actual incidence of these effects.

The mixture independently draws a repeating on-target dip train (45%),
background alone (17%), blended neighbour (10%), binary with a second
dip (10%), K-only artifact (10%) or sinusoid (8%). Only the first is
a positive. Some controls may be indistinguishable from a target, even
in ideal analysis. Real binaries could be worth studying separately.
Keep every system even if no T visit covers a dip. See [the complete
draw](challenge.py) for amplitudes and exposure integration.

## One paired decision

Use 512 consecutive independent queues of four, one review per queue
and method. Score each host in isolation. Choose the highest finite
score among non-abstentions, ties by smallest opaque ID. Empty queues
get zero credit. Credit requires an on-target train and a period whose
accumulated error over 1,400 days is at most half an injected duration.
This is a period test. It cannot demonstrate future phase accuracy.

Let W count queues correct only for joint and L count those correct
only for single. Under equal or worse joint yield on these independent
identically distributed queues, conditional on W+L, W is stochastically
bounded above by Binomial(W+L, 1/2). Require the exact upper tail at
W at most 0.025 and at least 16 net correct gains (3.125 percentage
points of capacity). No increase in total incorrect reviews, reviews
spent on controls or wrong periods on positive hosts is allowed.
These last three checks concern observed counts. They cannot certify
population noninferiority. Report all categories even on failure.

For planning, if the probabilities of a joint-only and single-only
success are 0.10 and 0.05, the probability of passing both primary
requirements is 81.2%. With 0.08 and 0.04 it is 70.8%. The calculation
in `power` averages conditional binomial tails over the binomial
discordance count. These are scenario assumptions and omit safety
checks. The real distribution and power for the full gate are unknown.

## Custody and replay

1. Commit this generator and protocol. Run
   `python -BI challenge.py prepare PRIVATE_DIR` once. Keep the seed
   private and freeze its printed SHA-256 and both detector definitions
   before generating systems. Do not tune on this draw.
2. Iterate `hosts((work / "seed").read_bytes())`. An operator wrapper
   must discard the fourth item, truth. Neither detector may see that
   item, the seed, queue position, identity or another host. Save one
   JSON object mapping each opaque ID to
   `[[single_period_or_null, rank], [joint_period_or_null, rank]]`.
   A null period abstains and still requires a finite numeric rank.
3. Commit the SHA-256 of the complete forecasts before joining truth.
   Run `python -BI challenge.py score PRIVATE_DIR predictions.json
   --sha256 SEALED_FORECAST_HASH --seed-hash FROZEN_SEED_HASH` once.
   Only unchanged technical retries or independent recounts are valid.
   Releasing the seed after the verdict retires the challenge. Record
   code revision and library versions for repeatability.

The generator and score are separately committed, but the operator
controls both processes. Hashes bind the disclosed files and cannot
prove nobody inspected truth. No result here permits promotion.
