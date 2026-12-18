# When a later observation is informative

The trigger for this [experiment](Trial.md) was a failure. In the
[previous test](../joint/README.md) weak follow-up often cost a good
first-instrument choice. The new rule fixes the initial period and keeps
a nomination even when the later instrument disagrees. The comparison
is between two shortlisting methods, upstream of specialist review.

## A prediction, then a conditional update

1. Run the [unchanged first-band screen](../joint/clocks.py) on K and
   its original period bank. Apply the same monotone transformation
   `5 log(1 + fit/5)` in both arms to compress the leverage of extreme
   peaks. The ordering of the first-band arm is unchanged.
2. At that clock project each event into T. Marginalize over 11 common
   linear drifts from −0.625 to +0.625 event durations per K span, in
   eighths of a duration with Gaussian weights of scale 0.28. Anchor
   the drift at the middle of the K baseline. There is one shared slope
   per hypothesis across *all* T visits. No independent recentering of dips.
3. At each slope measure the mean of two adjacent side levels minus
   the central mean. Each region needs two or more samples. Use the
   inverse-variance weights and short-cadence discount from the original
   procedure, and propagate the three variances. Call the depth d and
   precision I. Require at least half the prior clock mass to have
   coverage, and a prior mean expected signal at half depth of at
   least 1.5 noise units. Otherwise leave the score alone.

For a dilution factor f, let m = f times the primary depth and let
V be the propagated primary variance times f² plus (0.2 m)². This
allows some band and profile mismatch. With z = d sqrt(I) and
r = 1 + V I, the normal predictive log likelihood ratio against no
repeat at this clock is

    (z² − (z − m sqrt(I))² / r − log r) / 2.

Average the likelihood ratios over f = 0.15, 0.40, 0.70, 1.00 with
weights 0.15, 0.25, 0.40, 0.20, then over drift. A missing measurement
contributes a ratio of one. The logarithm of the resulting mixture is
a ranking term. The assumed Gaussian noise and priors are approximations.
Conditioning on a winning K peak can inflate its depth.

## Decisions fixed before the new draw

* Raise priority by at most 10 when the log ratio is at least 1.5 and
  at least two cycles contribute with effective count at least 1.4.
  Withhold the gain for an offset centroid, alternating depths or an
  opposite-phase dip above 4.5 noise units at the most supported slope.
  Missing centroid measurements cannot exclude a blend.
* Reduce priority only if the log ratio is below −1 and at least 80%
  of the prior clock mass has expected half-depth strength of three or
  more and observed strength more than two below that expectation.
  Double the log ratio with a floor of −8. Do not remove the nomination.
* Otherwise retain the original priority. For a host without a nomination,
  consider only the top near miss with no physical flags, initial fit
  at least −6 and primary contrast at least 3.5 noise units. Require
  repeated support and a combined fit of at least four. Rank any such
  rescue on the excess over four.
* The [retired trial](development.json) is development only. The new
  independent challenge decides whether a real blind test is justified.
  A real survey change requires successful fresh sky validation.
