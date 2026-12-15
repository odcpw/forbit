# fOrbit research 08 · Does the second signal need a second orbit?

**15 December 2026.** The joint search reduced the number of control stars sent to review by 79%. It still exceeded the registered limit. The separate test using supplied periods passed on a second telescope. No method was promoted, and no new object is claimed.

| Study | Evidence | What it supports |
|---|---|---|
| [Two unknown periods](joint/README.md) · [Mathematics](joint/Math.md) | 4,200 sealed K2 cases. Clean recoveries increased from 508 to 586 of 1,050. Review burden fell from 123 to 26 stars. | The gain passed all eight checks. The maximum was 12 review hosts overall. All eight review checks failed. |
| [Missing events in later observations](windows/README.md) | Six previously studied systems, one held. On five systems TESS saw 216 expected dips and 215 well-observed quiet windows where a half-period model predicted comparable dips. | This resolves the equal-depth ambiguity on those five systems. Shallow signals can remain undetected. |
| [Three-night motion](motion/README.md) | Only one of 14 Pan-STARRS fields provided three usable nights. One of 16 ordinary bright injections allowed a matched forecast. A separate visibility-selected sample yielded 9/10 recoveries with an orbital forecast and 0/10 with a line. | One field cannot establish generality. The visibility-selected results are exploratory. |
| [CoRoT measurement on TESS](transfer/README.md) | 2,100 sealed cases across seven TESS sectors. The guarded fit recovered 572 of 1,050 pairs versus 464. Both triggered on zero matched singles. | All eight checks passed for supplied clocks. This is an internal cross-survey replication. The shorter observation schedule left 404 stars without enough coverage for the guarded fit to pass. |

## What the two blind trials tell us

An accurately supplied period is valuable. The [earlier CoRoT result](../round-six/transit/README.md) transferred to TESS even with shorter observations. That comparison tests how to measure a dip at a proposed time. It says little about how to select those times from millions of possibilities.

When both periods were hidden we tested a different question. We compared a full two-clock fit against one clock, eclipses, alternating events and background noise. The raw correct-pair count increased by only 12. Control rejection explains much of the clean gain. Among the remaining primary-alone failures, some extra periods fit a smooth oscillation better than a transit. This analysis followed unblinding. A new model needs new data.

The most informative next comparison would give the joint model an evolving stellar-variability explanation and evaluate its predictions on later, adequately sampled intervals. Include windows where rival hypotheses disagree about an event. Keep the already opened stars out of the next blind test. For moving objects, measure actual usable detector area along predicted paths across three nights before choosing the sample size.

## Public reproduction

Use the [scientific Python environment](../round-four/README.md) and run from the root of a full checkout. These checks need neither a GPU nor a network connection.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI research/round-eight/joint/verify_math.py
python -BI research/round-eight/joint/record.py
python -BI research/round-eight/joint/diagnose.py
python -BI research/round-eight/transfer/experiment.py verify
```

These commands check the numerical derivation, public paired decisions, assignments and statistical gates. A successful verification means the recorded result reproduced, including failures. The two observational development studies and exact raw-data replays require the private archives described in each study.

The 3090 regenerated and rescored every K2 case. The complete TESS sample was regenerated locally and its anonymous cases scored separately on the 3090. The station also reproduced the later-window and three-night results. Replays check computation. They add no independent astronomical observations. All four projects stay separate from the live station's search, calibration and outreach decisions.
