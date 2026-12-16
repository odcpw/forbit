# Does the frozen activity check reduce reviews without discarding real dips?

**Registered 16 December 2026 before generating any injections for this trial.** The [earlier northern study](../../round-nine/trial/README.md) is development evidence. It motivated one specific question about the veto on an existing joint fit. The [original activity model](../../round-nine/rotation/README.md), including its priors and decision boundary, is the sole primary method. A new [two-latitude model](rotation10.py) is exploratory. No retrospective choice among models is allowed.

## Sample and custody

Use the [MAST SPOC two-minute sector listings](https://archive.stsci.edu/tess/bulk_downloads.html) cached in earlier studies. Require a listing across three consecutive sectors beginning at 2, 5, 8, 27, 30, 33 and 36. Only retrieve the first **two** light curves. The third listing is a coverage selection. Use a fresh salted order and assign unique targets round-robin, 480 per group. Selection SHA-256 is `22bfe48c04b1bf02db1c0fb218cacf9d9cdbeec651f097a659c56ba2bbd0049f`. The historical exclusion mask is `e38e50f8a8c0a075ecbdc88c7a1dbd50e88ce0131085452ccd0fd061a6defde8`.

Use the first 175 sky-eligible targets per group in that order. Require absolute ecliptic latitude above 55°, more than 3 arcminutes between proposals, more than 6 arcminutes from recorded previous stellar positions and more than 24 arcminutes from recorded motion fields. Exclude prior TIC lists, the station snapshot, the previous Kepler mask updated from the station, all previous northern trial proposals and downloaded positions, southern revisits and previous motion pointings. The simultaneous motion study uses a different latitude band. Enrollment is blind to detector output. Retrieval, sampling counts and synthetic engineering checks may be inspected before scoring.

Use [previous exposure checks](../../round-nine/trial/prepare.py) for both files. Verify product, identity, time origin, checksums and 13 consecutive good two-minute samples per independent bin, at least 600 bins and a span of at least 16 days per sector. Use the first 150 complete, eligible stars per group. Reject duplication, incomplete supply, changed inputs or ordering. All 1,050 backgrounds are fixed for inference. Freshness applies to recorded histories. The telescope and sky can share systematics.

Use [the same generator](../../round-seven/transit/trial.py) at 1,560 seconds, one independent draw per star. Each contributes two planted trains, the primary alone, untouched data and a binary. The [same initial CUDA search and CPU fits](../../round-nine/trial/run.py) receive anonymous time and flux only. Commit the complete input, assignment and source hashes publicly before scoring. Publish the prediction commitment before retrieving the votes and revealing the assignments. No filtering, threshold tuning, replacement draws or interim scoring. Custody is internal.

## Endpoints

Keep the original match on both periods within 0.1% and both event times within half a duration at the respective true event nearest day 65. This is extrapolation beyond the second sector. Measure three nested outcomes per star against the joint search. A veto can only remove an alert.

1. Review avoided when the joint search alerts on any of the three controls but the activity check clears **all** of them.
2. Correct recovery lost when a correctly matched pair is vetoed, irrespective of the controls.
3. Residual review when any matched control triggers after the veto, even if genuine variability is responsible.

Test the mean probability of avoided review above 0.5 percentage points, lost recovery below one percentage point of **all enrolled stars**, and residual review below 2%. Use one-sided size 0.025 each. This is a test of a review filter. Separately retain the previous clean discovery improvement requirement for any consideration of promotion. Neither the new differential model nor any arm of the development studies can trigger promotion.

| Sample | Minimum avoided | Maximum lost | Maximum residual |
|---|---:|---:|---:|
| 1,050 | 11 | 4 | 12 |
| Each 900 after removing one complete group | 10 | 3 | 9 |

The primary test must clear every cell overall and in all seven omissions. The cutoffs use one-sided binomial tails at the three null boundaries. Conditional on the fixed observations, draw outcomes across stars are independent Bernoulli variables with possibly different probabilities. In the tail at least one count beyond the mean the binomial comparison bounds the relevant Poisson-binomial tail, with monotonicity extending it across each null. See [Tang & Tang, theorem 2.1](https://arxiv.org/abs/1908.10024). Requiring all tests is an intersection-union decision. Under any failed requirement the chance of clearing every check is bounded by that requirement's size. No independence between endpoints or omissions is assumed.

For planning require at least 90% joint power under a large, useful alternative. If group averages are at least 2.2% avoided, at most 0.03% lost, and at most 0.3% residual, the same comparisons with a union bound over 24 failure events give a 95.69% floor (rounded down). These are optimistic design conditions, especially for residual alerts. This study can easily miss smaller effects.

A clean recovery is correct plus zero matched control alerts. For clean gains G and losses L require the [previous criterion](../../round-six/transit/Protocol.md) `3^G ≥ 40 × 2^(G+L)` overall and in each omission before considering a discovery improvement. The power bound above concerns the three review endpoints only. No automatic production change or outreach is authorized. The [independent-rate model](rotation10.py) receives the same early pair and normalized flux, with 96 fixed frequencies and the same depth and evidence thresholds. Its results are descriptive.
