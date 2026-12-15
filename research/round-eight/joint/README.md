# Two hidden orbits on 1,050 new K2 backgrounds

**15 December 2026 · blind evaluation failed the review limit.** Joint fitting increased clean recoveries from 508 to 586. The new search alerted on controls belonging to 26 stars. The maximum was 12. The existing survey remains unchanged.

[Mathematical derivation](Math.md) · [Registered design](Protocol.md) · [All paired decisions](pairs.jsonl) · [All eight checks](result.json)

## What improved?

Every star supplied four versions of the same observations. One contained two planted trains of transits. The three controls were a primary alone, the untouched star and a simple eclipsing binary. The detector received time and flux alone. A correct pair required both periods within 0.1% and both predicted event centers within half a transit duration of the true event near day 37.5. A clean recovery also required silence on all three controls for that star.

| Outcome out of 1,050 | Separated fit | Joint fit | Change |
|---|---:|---:|---:|
| Both planted clocks recovered | 583 | 595 | +12 |
| Incorrect pair alerts | 22 | 16 | −6 |
| Clean recoveries | 508 | 586 | +78 |
| Alert on primary alone | 27 | 21 | −6 |
| Alert on untouched observations | 11 | 1 | −10 |
| Alert on binary | 105 | 15 | −90 |
| Distinct hosts with any control alert | 123 | 26 | −97 |

The clean rate increased from 48.38% to 55.81%, a gain of 7.43 percentage points. The number of hosts requiring review on the controls fell by 78.86%. The controls share backgrounds and their counts overlap. Some unmodified stars may contain natural signals. These numbers measure review burden on a specified challenge. They cannot predict discoveries per million real stars.

**Most of the improvement came from rejecting competing explanations.** On paired scenes alone, the joint model gained 75 hits and lost 63. The small net change does not establish better raw sensitivity. Of 138 clean gains, 74 came from an originally missed pair and 64 from pairs correct under both fits whose controls cleared. Among 60 clean losses, 55 lost the paired hit and five gained a control alert. Across the controls the new method cleared 104 previously flagged hosts, kept 19 and added seven.

## Campaign checks

| Campaign | Correct pairs, old → joint | Clean pairs, old → joint | Joint control hosts |
|---|---:|---:|---:|
| 2 | 74 → 69 | 64 → 68 | 6 |
| 3 | 87 → 93 | 76 → 91 | 3 |
| 7 | 94 → 102 | 84 → 102 | 1 |
| 13 | 110 → 117 | 89 → 112 | 12 |
| 14 | 65 → 58 | 59 → 58 | 1 |
| 16 | 85 → 88 | 72 → 87 | 2 |
| 17 | 68 → 68 | 64 → 68 | 1 |

The registered gain bound was $5.77\times10^{-7}$ in full and at most 0.00116 after dropping one campaign at a time. All eight gain checks passed. **Every review check failed.** The full control count was 26/1,050 (2.48%). At this count the one-sided calculation returns an uninformative upper bound of 1. The seven reduced samples held 14–25 control hosts against a maximum of nine each. Even omitting campaign 13 fails. The stated planning floor assumes losses and review rates much smaller than observed. It does not quantify the power achieved here.

The freely drawn period ratios gave 482 clean recoveries versus 421 of 857. Near 2:1 the counts were 46 versus 35 of 82. At exactly 2:1 they were 58 versus 52 of 111. These descriptive results give no subgroup permission to pass.

## What remains unexplained?

This [diagnostic analysis](diagnose.py) was chosen after unblinding and leaves every decision intact. [Aggregate data](diagnostics.json) include the private control checks.

- Ten of the 26 flagged hosts triggered in both the primary-alone and binary versions. Nine of those ten returned the same two periods to 0.1%. Only four of 15 flagged binaries included half the injected primary period.
- Of the 21 primary-alone alerts, 20 had a unique period match to the planted primary. We took the other fitted clock back to the original, unplanted observations. Eleven of the twenty fitted durations were at least ten hours. This is descriptive. We did not impose a width cut.
- On those same 20 backgrounds we compared a fixed dip with a smooth wave at the fitted period and its first overtone, using the same covariance and drift calculation on the original normalized observations. The wave uses sine and cosine at both frequencies. For 18 the positive dip exceeded 25 log units against noise. In 11 the wave scored above both the dip and noise. In ten a positive dip still added at least 25 units after fitting the wave. These conditions overlap. The 20 clocks were selected on versions of the same light curves. This is neither independent confirmation nor a count of astrophysical objects.

A worthwhile next comparison would let stellar variability evolve between observing blocks and test its predictions against a stable dip on later data. It must include binaries, coherent oscillations and genuine resonant pairs. Reserve entirely new observations. These campaigns are now spent.

## Evidence and reproduction

The [method](https://github.com/odcpw/forbit/commit/b37090f) preceded all trial draws. The public [case and key commitment](https://github.com/odcpw/forbit/commit/caea2af) preceded scoring. The RTX 3090 received anonymous time and flux arrays. Its [decision seal](https://github.com/odcpw/forbit/commit/830807d) preceded opening the local key. Shared backgrounds can reveal pairings to a malicious operator. This was internal procedural blinding without an external custodian.

We retrieved all 1,715 selected [K2 products](https://archive.stsci.edu/k2/download_options.html) and checked original bytes, identities and cadence. The first 150 eligible stars per campaign entered, with 76 sampling holds, 54 history or field exclusions, 18 neighbor exclusions and 517 surplus. The live K2 acquisition ledger contributed 4,615 prior IDs, 19 in the download pool. Those IDs and the prior sky snapshots remain private. The register describes the sampling and exclusion boundary.

From this directory use the [scientific Python environment](../../round-four/README.md). Public checks work offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI record.py
python -BI verify_math.py
python -BI diagnose.py
```

For each row in the ledger, the first array records campaign, ratio group, two planted clocks and four opaque tags. The next holds estimated clocks for the paired scene, separated then joint. Empty arrays mean no alert. The last holds digests of estimated clocks for each control in primary-alone, untouched and binary order. An empty result has a known digest. The verifier recomputes decisions, assignments, matches and omissions, and checks 22 method and history files. Access to the original data is required to reproduce the measurements.

For an exact private replay set the four roots to the original research reserves. The round-eight root contains the complete K2 downloads, selection records, station history, live K2 history and original random draws. The station argument is the installed directory containing [gpu.py](../../../station/gpu.py), [fold.cu](../../../station/fold.cu) and the usual local dependencies. Omit that argument to verify the input regeneration alone.

```sh
python -BI custodian.py replay "$FIVE" "$SIX" "$SEVEN" "$EIGHT" --station "$STATION"
python -BI diagnose.py --anonymous "$EIGHT/joint/anonymous" | cmp - diagnostics.json
```

The original acquisition used [collect.py](collect.py), the [station exposure snapshot](../../round-five/exposure.py) and the [live K2 manifest snapshot](used.py). A new draw would be a new study. The replay creates temporary files, reuses the committed draws and fails on changed inputs or decisions.
