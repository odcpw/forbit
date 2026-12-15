# Trial 01 · Do cleaner individual events improve pair decisions?

**Inconclusive.** With unmodified observing times, all three analyses accepted the same 113 of 183 paired injections. Both engineered gap arms had zero accepted proposals, including genuine pairs. The experiment could meet neither stress requirement. This is a failed validation gate.

The [frozen protocol](Protocol.md) preceded the generation of the hidden signals. Its [public commit](https://github.com/odcpw/forbit/commit/bb330c16d7d5913f8dae437b34367d4d44b7e123) fixes the acquisition list, code, versions and criteria. The [decision commit](https://github.com/odcpw/forbit/commit/aa7c33c1c3aa4d000e84c3ae3f73cb448adac7ea) records the input and truth hashes and all anonymous decisions before release of the [seed and labels](result/reveal.json). Code and data were processed locally in separate stages. This supplies a public record of the decision order without independent custody.

## Instrument and sampling

We used [NASA Exoplanet Archive CoRoT exoplanet time series](https://exoplanetarchive.ipac.caltech.edu/bulk_data_download/) from four different long runs, selecting 48 distinct identifiers per run without examining their flux. The short IRa01 observation used for the format check was separate. Nine positions fell within 180 arcseconds of an earlier accepted position. The other 183 provided sufficient coverage. All 192 FITS files were available, totalling 255,859,200 bytes. The [retrieval script](acquire.py) parses the archive list as text. [Hashes](sources.json) identify the files. Source observations stay in the archive.

| Run | Enrolled | Eligible | Natural pairs accepted by each method |
|---|---:|---:|---:|
| LRa01 | 48 | 47 | 22 |
| LRa02 | 48 | 46 | 28 |
| LRc01 | 48 | 46 | 36 |
| LRc02 | 48 | 44 | 27 |

The two clocks are supplied in every scene. We measured the later vetting step, separate from finding an unknown period. Each host contributes two single/pair contrasts, for 732 scenarios in total. They share backgrounds within hosts. The conditional 97.5% upper bound for losing baseline natural pair recoveries was 3.21% from 0 of 113, under exchangeable independent host outcomes. The four runs share instrumental effects. No single-source case was accepted. Real sky incidence and any real discovery rate remain unknown.

## Why a pass was impossible

I applied an engineered five-point gap pattern to already interrupted telescope observations without checking the resulting coverage first. This was a design error. The original geometry worked in a regular synthetic grid. Here, only 15 hosts had enough separated events in both halves and a passing primary signal, even before requiring a strong second detection. The minimum comparison counts were 20 and 30. We preserved those thresholds. The [after-reveal diagnostic](../diagnostic/README.md) reports both attrition and the change in actual fitted depths. The [native-sampling check](../native/README.md) is exploratory. None of these can rescue the original experiment.

Future work should budget comparison cases from the *joint* observing window, primary visibility, secondary coverage and power. Count multiple observations of a host together, report the unselected population alongside any enriched stress set, and reserve previously unseen fields before making a new decision. For related work see [simultaneous systematics filtering](https://arxiv.org/abs/1510.05133) and [Wōtan's detrending comparison](https://arxiv.org/abs/1906.00966).

## Replay

See [the round guide](../README.md). All inputs, outcomes and seeds here are now open. A repeat tests reproducibility only.
