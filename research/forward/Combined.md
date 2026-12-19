# Does expansion followed by timing refinement earn more reviews?

We specified the [combined procedure](combine.py) as a test in its own
right after seeing exploratory results from the [earlier experiment](../physical/).
Freeze the code and decision rules before a new draw. No thresholds are
fitted to the new outcomes.

## One budget

Draw 4,096 fresh synthetic hosts with the unchanged
[population](../physical/population.py) and independent random seed.
Use its [existing distributions](../physical/Protocol.md), including
correlated heavy-tailed backgrounds, contaminating sources, timing
variation and uncertain period proposals. A true transit accounts for
42% of draws. Every method sees the same proposed periods and the same
two light curves. The initial clock search uses only the first curve.

Partition in generation order into 1,024 queues of four. The highest
ranked nominee wins one review, breaking ties by smallest opaque ID.
Nobody else receives a slot. A queue with no nominee scores zero.
One point requires the injected target and a period p satisfying

    1,400 days × |p / true period − 1| ≤ injected duration / 2.

Any other filled slot is a false review. Count wrong periods on targets
and reviews of controls separately. This benchmark fixes access to the
measurements and the number of review slots. Additional computations
have a cost, and empty slots can become filled.

## Two prespecified tests

Run the previous [detector](../physical/detect.py) unchanged. Its
`physics` and `selective` rankings use the same nominees and periods.
The `refined` arm keeps the physical score and changes only the
[period estimate](../physical/Periods.md). The `expanded` arm may add
[up to three proposals](../physical/Generation.md) on abstaining hosts
and keeps the original proposals among the potential rivals. The
`both` arm refines the period on each expanded nomination while holding
the physical rank fixed. All existing nominees retain exactly their
`refined` decision.

1. **Combined detector.** Require at least 32 net additional correct
   slots against each of `physics` and `selective`. Require at least
   one net gain against `refined` to isolate the value of expansion.
   All three comparisons must pass their statistical and safety checks.
   Report `both` against `expanded` separately as a timing diagnostic.
   This last comparison must never change the winning host.
2. **Competing explanation.** Independently compare the
   [alternative activity term](compete.py) in `full` against `physics`,
   requiring at least 32 net gains and the same checks. Keep the original
   nominees and periods. Also omit the binary term from `full` and report
   `no_binary` as a diagnostic. Neither diagnostic can qualify a method.

For each required comparison let W count queues correct only under the
new method and L those correct only under the comparator. The net gain
is W − L. Under independent identically distributed queues with no
improvement, the conditional probability that a discordance favors the
new method is at most one half. Require

    P[Binomial(W + L, 1/2) ≥ W] ≤ 0.01.

Use probability one with no discordances. The combined test is a
conjunction. If any required effect is absent, passing the whole test
requires falsely rejecting at least that specific null. The two
prespecified tests therefore spend at most 0.02 familywise by the
union bound, regardless of their dependence. This limit concerns
these tests on this draw. It does not apply across research iterations.

For every required comparison also require no observed increase in
false reviews, reviews of controls, wrong periods or empty slots.
Require no decrease in correct faint selections and separately in
correct weak selections. Faint means nominal primary strength at most
eight. Weak means the sum of squared injected signal divided pointwise
by squared reported errors in the second series is below nine. These
overlapping subgroup checks concern counts and cannot establish
noninferiority in a wider population.

## Custody and replay

1. Run `python -BI combine.py prepare PRIVATE` with a new private
   directory path. Commit the printed `combined-seed` digest and the
   distinct `reliability-seed` digest in the shared `seals.sha256`.
2. Run `python -BI combine.py predict PRIVATE --workers 4`. Commit
   `combined-forecasts` and `reliability-forecasts` before opening
   either set of answers. The simulator uses hidden parameters to draw
   measurements. The detector receives just the two series and period
   bank for one host. The controller associates the returned decisions
   with the opaque identifier.
3. Run `python -BI combine.py score PRIVATE`. The scorer checks the
   prediction hash, host order, eligibility, periods and rank invariants.
   Publish the retired 32-byte seed as hex in `retired-seed.hex`.
   From this directory, `python -BI combine.py recount --workers 4`
   regenerates the forecasts offline, checks their digest and prints
   all gates. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`
   for parallel runs.

Commitments detect file changes. One operator controls both steps.
Independent custody, actual discovery probabilities and performance on
unseen stars all remain unestablished. Even a synthetic pass would
require a separate prospective sky test before adoption.
