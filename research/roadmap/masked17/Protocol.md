# 17 · Does a separate search recover a second period?

**Retired development test.** The [alternate seed](../residual17/) reused
earlier peaks. Here, search the long range again after removing the
dominant short-period signal. The target is a separate long-period dip
with independent phase. The [earlier experiment](../lattice/) instead
placed extra light loss on an existing short-period eclipse. Masking
could erase exactly those coincident events.

## Common inputs

Use the first 100 retired [geometry](../geometry/) backgrounds, including
missing observations. These are the same 100 used for early development.
Simulate four versions per background using the same cadence and the
[existing integrated profiles](../joint17/inject.py). Use one long
period uniform over 65–180 days with width 0.12–0.28 days and depth
400–3,000 ppm, and one unrelated short period over 1.7–17 days with
width 0.09–0.24 days and depth 2,000–16,000 ppm. Depths are log-uniform.
Use independent random phases and limb-darkened profiles. Check dilution.
Keep the unchanged star, long signal alone, short signal alone and both.
A real signal may exist in any background. These injections simulate
unresolved light loss and cannot locate its source.

Publish the design and a private seed commitment before simulation.
Publish the input commitments before running the station. Send only
data through quarter 11 and anonymous assignments first. Publish the
early choices before sending later data. Keep the data and key private.
These safeguards separate time and labels within a development sample.
They cannot make these stars new again.

## Procedures

* Run the expanded 60–300 day procedure unchanged on early observations.
  Repeat the same grid on the same input to check numerical stability.
  Reuse the station's six Astropy fits and existing expanded selector.
* Find the 0.7–60 day peak using only early observations. At short-peak
  SNR of at least 12, remove the fitted transit windows using the
  station's existing mask. Refit a local background in each quarter
  and run the same expanded 60–300 day procedure once on the residual.
  Use this period whenever at least 800 points spanning at least
  180 days remain. Otherwise keep the original period. Do not choose
  between the two based on late evidence.
* For each included early point fit a line to the retained samples
  0.5–1.5 days to either side, clipped at the same quarter. Subtract
  its prediction at the center and restore a unit baseline. Require
  at least eight samples per side and fall back to the original value
  where the two-sided estimate is unavailable. Excluding the center
  avoids fitting away the target itself. The sides can contain eclipses.
* Give both choices exactly the same unaltered measurements for
  verification. Recalculate the box SNR at the fixed early clock,
  apply station flags and require at least one later event. Record a
  quiet-window check at phase +0.371 with the same duration and period.
  Count quiet-window estimates above 5 when at least two later events
  are measured. Report missing measurements separately. Do not tune
  any cut based on this check.

## Decisions

Credit a clear long signal only within 0.02% of its assigned period
and within half the injected width at both endpoints. Also report
correct proposals before verification. Compare each intervention on
the same star. Record off-target support on positive versions and
review burden on negative versions. Keep the two comparisons per
background separate. Report missing observations in every denominator.

Advance only to **designing** a larger study if both-signal recoveries
increase by at least five net, target-only recoveries lose at most one
net, neither negative version increases alerts, neither positive version
adds off-target calls, and repeat grids reproduce every peak. Require
at least 90 hosts with all four versions measured. Otherwise stop
this version and attribute losses to the proposal, verification or
coverage before considering another test. No live promotion, candidate
claims or external contact can follow from this pilot.
