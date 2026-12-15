# Which measurements can we afford to drop?

**Development on previously opened observations.** This is a replay of [CoRoT 01](../../round-three/blind/README.md). It changes no original decision. Both orbital clocks are supplied. We measure an intermediate vetting step, with synthetic dips on real telescope backgrounds. None of the numbers below measures discovery yield on the sky.

## A useful veto to question

Round 03 required the uncorrected secondary to pass before a corrected measurement could count. Under that rule, all four masking methods still recovered 113 of 183 naturally sampled pairs. A later correction could lose a recovery but could never add one.

We therefore also measured each method independently, retaining the common primary check. At all 16 phases we kept only observable cycles whose centres were separated from the first signal. We then applied the same rank, sign, coverage and score requirements to each method's measurements. A host counts once if the pair was accepted and its matched single was rejected.

| Observing run | Eligible | Original | Separate centres only | Guarded fit | Guarded gains / losses vs separate centres |
|---|---:|---:|---:|---:|---:|
| LRa01 | 47 | 22 | 27 | 35 | 8 / 0 |
| LRa02 | 46 | 28 | 38 | 42 | 4 / 0 |
| LRc01 | 46 | 36 | 41 | 44 | 3 / 0 |
| LRc02 | 44 | 27 | 36 | 38 | 2 / 0 |
| All | 183 | 113 | 142 | 159 | 17 / 0 |

All four masks counted 159 distinct pairs. No single-source control was accepted. The 46 additional guarded recoveries compared with the original rule include 29 already gained by changing the veto and ranking. Only the remaining **17** distinguish the guarded fit from the separated-centres comparison here. The guarded procedure also changes the noise estimate and available cycles. This comparison cannot identify their individual contributions. Every method rejected every engineered gap case, including the pairs. False-alarm suppression remains unresolved.

This comparison was chosen **after seeing outcomes**. The reproducible hypothesis for a new experiment is [guarded versus separate centres](standalone.py), with matched single controls and paired host-level gains and losses. These observations provide no evidence that the adaptive blend itself adds useful recoveries.

## Where the extra information came from

We refitted the same events on the original background, with the primary added and with both signals added. The first difference measures contamination and the second measures sensitivity to the planted secondary. We counted changes above 0.0001 ppm. Multiple cycles of a host share observations and are descriptive.

| Natural sampling | Events measured | Events affected by primary | Largest absolute bias, ppm | Hosts with extra events vs guarded |
|---|---:|---:|---:|---:|
| Nominal mask | 3,485 | 48 | 2,269.36 | 45 |
| Guarded mask | 3,429 | 0 | 0 | 0 |
| Clean rescue | 3,443 | 0 | 0 | 13 |
| Adaptive blend | 3,443 | 36 | 7.42 | 13 |

The nominal mask omits exposures overlapping the first predicted dip. The guard adds one integration time on either side. If a guarded fit lacks enough support, clean rescue expands the local fitting interval by one integration time on each side, still excluding every guarded sample. This recovers 14 additional events on 13 hosts. It assumes the longer interval still follows a local linear trend. With engineered gaps, rescue raised support from 170 to 183 events without recovering any additional host.

The blend added no events beyond clean rescue. It reduced the modeled white-noise variance on 178 natural events by at most 0.55%, while admitting some primary contamination. The simpler guarded method remains the more informative comparator.

## How the blend decides

Use the [linear estimator](../../round-three/math/README.md) with zeros in the excluded positions. Let c be the clean weights, n the nominal weights, d = n − c, and w = c + λd. For the samples inside the guard, the simulated primary contributes a deficit between zero and 0.035. If B is 0.035 times the larger of the sums of positive and absolute negative nominal weights on these samples, the absolute primary contribution to w is bounded by λB.

The [adaptive calculation](adaptive.py) uses a 100 ppm budget, 5% of the smallest injected secondary depth. It chooses λ in [0,1] with λB ≤ 100 ppm to minimize

    σ² ‖c + λd‖² + λ² B².

The unconstrained minimizer is −σ² (c · d) / (σ² ‖d‖² + B²). Clip to the feasible interval. Prefer clean weights when the denominator is zero. Use a sole nominal fit only if its bound fits the budget. The robust scatter estimate for choosing weights excludes both predicted signals with timing margins at each tested phase. The score retains the guarded noise convention for both rescue and blend. The scorer sees neither the true timing offset nor the matched control. The risk calculation is a model for fixed weights, affine trends, the assumed template and independent equal-variance noise. Real stellar variability, timing drift, larger primary amplitudes and shape errors can invalidate it.

## Replay

Use the [round 03 runtime and cached FITS instructions](../../round-three/README.md). From this directory run

```sh
OPENBLAS_NUM_THREADS=1 python -I replay.py --check
```

The replay checks the previous seals, all 732 generated inputs and original decisions, and both standalone votes against the full fitting routine. It also checks support, leakage and summary agreement. Omit `--check` to print the [field and pooled counts](summary.json). No new telescope observations or station access are needed after caching the previous inputs.
