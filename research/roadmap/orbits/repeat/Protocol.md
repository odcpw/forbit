# 05 · Does alternating depth predict a new TESS visit?

Use all 179 stars from the [earlier timing study](../../../round-eleven/timing/README.md).
Reuse its two early sectors and committed refitted clock P, with the recorded
fallback unchanged. These stars have been studied and the third sector is
already known. Skip it entirely. Use the first listed sector strictly after
the third, in the same frozen set of SPOC two-minute lists through sector 96.
Keep missing or unusable visits in the denominator. No replacement sectors,
ephemeris updates, manual exclusions or scanning later data for a better fit.
Commit the eligible file list digest, forecast digest, code and rules before
acquiring those later products. Same investigators hold the keys.

The question is whether a **2P pattern** predicts contrasts between successive
dips better than a single repeating depth at P. A difference may reflect
alternating eclipses, variability, blending or artifacts. A tie leaves other
orbits possible. There is no independent physical label here.

## Fixed measurements

Use the earlier checksum and 26-minute extraction. Recover the original
box duration from the two early sectors. Let each trial center retain a
local window of half-width min(2 durations, 0.49 times the trial spacing).
Use the original duration and integrated box, including fractional edge
bins. Fit a straight line to out-of-box bins, requiring at least two on
each side. Regress its signed flux deficit on the box fraction through
zero. Require sum of squared fractions at least 1.5. Round each depth
to 0.001 ppm. Retain signed values. Missing data never imply zero depth.

Within each visit, pair even cycle 2j with 2j+1 only. Windows and samples
are disjoint within a trial. A contrast is the first depth minus the
second. Predict a common contrast of zero or an alternating contrast a,
the median of all training contrasts. Require at least one complete pair
in each of the two training visits. Record whether the two separate
medians agreed strictly in sign. Do not select cases on that sign.

* **Primary.** Trial spacing P at the early epoch.
* **Shift check.** The same calculation starting P/4 later, a check of
  phase specificity. Real variability may occur here.
* **Skipped-event check.** Spacing P/2 at the original epoch. This tests
  whether the original dips can be distinguished from intervening times.
  Require adequate baseline as above. Failure to observe a midpoint
  supplies no evidence. This check covers a different alternative.
* **Reversal.** Also predict −a in the primary trial, with the same pairs.

## What counts as information

For an observed contrast d, score the reduction in absolute error
(|d| − |d−a|)/|a|. If a is zero the forecasts coincide and the score is
zero. Each score lies in [−1,1]. The unit of comparison is a star.
For n ≥ 3 held pairs report the sign of their sum, and separately the
decision that survives an arbitrary replacement of any one pair.
Positive requires sum − maximum − 1 > 0. Negative requires
sum − minimum + 1 < 0. Otherwise abstain. Evaluate with exact integer
numerators in twice the rounded depth units. A damaged block covering
several pairs breaks this assumption. Do not assume the pairs independent.

Report denominators at every step and votes by group, sign stability and
visit gap. Compare positive decisions with reversal and with the
phase-shifted clock on the **same eligible hosts**, including the effect
of leaving each later sector out. If the primary has no excess over
either comparison, or omitting a sector eliminates either excess,
stop there. Even a positive contrast supports further study only.
There is no promotion, error-rate or unique-period claim. Keep these
diagnostics separate from the velocity-only reference check.
