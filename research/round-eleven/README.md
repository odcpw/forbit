# Round 11 · Does the signal belong to the star?

**16 December 2026.** The ten unmatched TESS signals from [Round 10](../round-ten/trial/Later.md) have now been checked against target pixels, neighbouring stars, archival pipeline reports and later observations. **None merits a discovery claim or specialist referral.** The timing and moving-object experiments both improved on their baselines. They remain research methods. No change was made to survey priorities, scheduling or promotion criteria.

| Study | Result | Main limitation |
|---|---|---|
| [Source identification](sources/README.md) | Four of ten signals were displaced toward catalogue variables. Eight were predicted best by a wave on the fourth visit, one by a constant and one by a dip. These categories overlap. | The single remaining dip has prior pipeline coverage, a repeating secondary and an unresolved neighbour. |
| [Timing on measured events](timing/README.md) | Predictions with matching period and timing within five minutes improved from 21 to 39 on 179 stars. Of the 24 changes, 21 gained a hit and three lost one. | Only 77 stars had a qualifying later event. Of those, 55 were eclipsing binary targets. All observations came from TESS. |
| [Motion on independent fields](motion/README.md) | Correct positions rose from 98 to 133 of 160 bright injections and 17 to 45 of 160 faint injections. The simpler refined mean recovered 131 and 32 respectively. | Just five independent fields passed three-night image requirements. Most faint signals never reached the third-night test. |
| [Research archive](storage/README.md) | A verified transfer preserves completed studies, including hard links, before an operator can retire an exact remote copy. | Only completed research reserves are eligible. Growing evidence collections still require a capacity plan. |

## What the timing result means

Among the 65 stars where both predictions agreed with the later period within 1%, the median absolute error fell from 10.14 to 2.45 minutes. This measures precision on the subset with comparable periods. The 21 and 39 hits above include all 179 stars in the denominator. A missing reference is never counted as a success.

The result warrants a separate trial on a larger set of real planet transits with independent event times. The motion comparison points to improving the first two nights of faint-source detection. Any change to the actual search still requires fresh blind validation with explicit promotion criteria.

## Verify published decisions

Run from the repository root using the [scientific Python environment](../round-four/README.md).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd research/round-eleven
python -BI sources/review.py
python -BI timing/catalogue.py
python -BI motion/transfer.py
```

These commands use the published measurements and commitments. The individual studies explain how to repeat computations from private inputs. The [initial timing and motion protocols](https://github.com/odcpw/forbit/commit/82d942e68045b9434c3c9876d916e64b1528f61e), [179 early forecasts](https://github.com/odcpw/forbit/commit/cece973e6ee35e95f968e5e67f94e3056ad74e75) and [motion input commitment](https://github.com/odcpw/forbit/commit/eb321bdadeedb10271899d8b17a69063e167ee97) establish the sequence. Replaying a committed result establishes reproducibility on those inputs. It cannot add independent observations.
