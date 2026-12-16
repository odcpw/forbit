# The activity filter repeated its effect and still missed the target

**16 December 2026.** On 1,050 fresh TESS backgrounds the frozen stellar-activity check prevented **24 of 49 control stars** from triggering a review, without removing any of 757 correct two-period detections. This confirms a useful reduction in this sample. The 25 remaining control stars exceed the registered limit of 12. The primary test failed. There is no promotion.

[Protocol](Protocol.md) · [Aggregate results](result.json) · [All anonymous decisions](decisions.jsonl) · [Rotation model](Rotation.md) · [Timing transfer](../seasons/Transfer.md)

## Where the alerts went

| Method | Correct pairs | Wrong pairs | Clean recoveries | Control stars | Primary only | Untouched | Binary |
|---|---:|---:|---:|---:|---:|---:|---:|
| Joint search | 757 | 34 | 746 | 49 | 46 | 1 | 27 |
| Frozen activity check | 757 | 18 | 750 | 25 | 23 | 1 | 14 |
| Exploratory differential rotation | 757 | 19 | 748 | 29 | 27 | 1 | 15 |

There is one row of decisions per star, comprising one planted pair and three related controls. The last three columns can overlap. A star with two control alerts still counts as one review. Removing a review only improves the clean count if the same star also had a correctly recovered planted pair. That happened four times. The more elaborate rotation model did not improve these totals over the frozen check.

## Registered comparisons

| Outcome across all enrolled stars | Observed | Required | Result |
|---|---:|---:|---|
| Stars spared a review | 24 (2.29%) | ≥11 | Passed |
| Lost correct pairs | 0 | ≤4 | Passed |
| Stars still triggering review | 25 (2.38%) | ≤12 | Failed |
| Clean gains and losses | 4 gains, 0 losses | Evidence factor ≥40 | Failed at 5.0625 |

Every whole-group omission also failed the residual burden and clean gain requirements. The remaining control count ranged from 16 to 24 in sets of 900, each with a limit of nine. All seven omitted-group tests passed the avoided-review and lost-recovery requirements. These checks use overlapping samples.

For the two passing overall components, the registered upper bounds on the one-sided tail probabilities were $1.75\times10^{-9}$ for avoiding reviews and $2.62\times10^{-5}$ for lost recoveries, rounded upward. The latter tests loss below one percentage point of **all 1,050 enrolled stars**. Zero observed losses cannot rule out losses elsewhere. The planning bound assumed at most 0.3% residual reviews, far below what we observed. It was never a guarantee of adequate power for a small clean-recovery gain.

In the [northern development comparison](../../round-nine/trial/README.md), reviews fell from 34 to 18 with all 712 correct detections preserved. In the southern trial, they fell from 49 to 25. The direction repeated. Both samples use the same generator and telescope. The injected signals have stable periods and relatively large depths. Transfer to grazing, shallower, time-varying or long-period signals is open.

## Why look at the controls again?

The [post-reveal analysis](diagnose10.py) uses the [previous fixed-template diagnostic](../../round-eight/joint/diagnose.py) with the TESS exposure duration. Among 25 residual review hosts, 23 raised a primary-only alert. Each contained one period within 0.1% of the injected primary. The other period was never within 0.1% of one third, one half, twice or three times that primary. Thirteen hosts alerted on both primary-only and binary controls and both reported periods agreed to 0.1% in all thirteen.

On the original, unmodified photometry at the selected second clock, all 23 had a positive dip with a log score of at least 25 over noise. On 21 the dip added at least 25 log units after fitting a smooth wave. These clocks were chosen using the same background. That makes this a diagnostic of the source of review burden, with no independent significance attached to the score. See the [aggregate counts](diagnostics.json).

The control definition is intentionally conservative. It counts real stellar variability and unrelated transits alongside systematic effects. The [third-visit evaluation](Later.md) uses later flux to test recurrence. Nothing in that analysis retroactively removes a control alert.

## Data and blinding

A salted order across seven disjoint sector groups supplied the sample. All 1,392 requested first observations and 1,225 second visits arrived. Three of the 1,225 offered pairs failed the sampling requirements and 172 were beyond the preselected quotas. Each group supplied 150 stars.

An independent Astropy check on the full 1,225 proposals found minimum separations of 3.015 arcminutes between proposals and 6.035 arcminutes from 407,670 recorded stellar positions (rounded to three decimals). No proposal fell within 24 arcminutes of any of 2,732 previous moving-object pointings. The stars were concentrated near the southern ecliptic pole, with ecliptic latitude between −88.63° and −64.25°. This is a comparison on repeatedly observed stars in these fields. It cannot estimate the prevalence of planets.

The two methods following the joint search only filter proposed pairs. Both receive the same original clock pair. The primary model considers stellar variability at either proposed period. The exploratory model adds a finite bank of independent rotation rates with two latitude bands. [Derivation and numerical verification](Rotation.md).

Each star supplies four matched cases. Their common real observations can contain genuine stellar signals. The [generator](../../round-seven/transit/trial.py) plants a persistent pair, the primary alone and a binary, and leaves one copy unaltered. The basic test requires the joint search to recover both periods and the events nearest relative day 65 within the original tolerances. Clean recovery additionally requires silence on all three controls. A review is one star triggering at least one control. The trial does not assume that every control alert is astrophysically false.

### Commitments and correction

1. [Protocol and source](https://github.com/odcpw/forbit/commit/dd7738e81ab00d3defcb8c6bdb7f84f18cbf2896) before generating injections.
2. [Original input commitments](https://github.com/odcpw/forbit/commit/947806e3474e2a80b10d7b7b9a1971a27860230c) before sending anonymous photometry to the GPU host.
3. [Import correction](https://github.com/odcpw/forbit/commit/a5b83fd1a0c89c9592d403091fdc39b281ecdc91). The first launch stopped in GPU initialization. An archive helper imported a module with the same name as the station archive. No case had been read by the scorer and no predictions existed. The correction moved one import into the collection function. Exactly one source digest changed. Rebuilding from the observations and original draws reproduced the same inputs, roster, assignments and draw commitments. Neither the detector nor the decision rules changed.
4. [Prediction seal](https://github.com/odcpw/forbit/commit/627673b3c562d8828383a9b264fcd6b13a574ab7) before retrieving the anonymous predictions and opening the assignments.

The same project held the answers separately from the scorer. Every enrolled star remains in the denominator. The public commitments allow a recount and code audit. Independent field replication needs fresh data and fresh custody.

## Reproduction

From the repository root with the [scientific Python environment](../../round-four/README.md), run

```sh
python -BI research/round-ten/trial/record10.py
python -BI research/round-ten/trial/verify_rotation.py
```

The first command checks all 45 frozen source and protocol hashes, the commitment chain, clock matches, votes, primary endpoints, clean gains and seven group omissions. Every line of [decisions.jsonl](decisions.jsonl) contains the group, injection family, planted clocks in relative days and four anonymous tokens. The corresponding records have a joint proposal and two retention flags. Control proposals are hashes. Comparing each hash with the digest of an empty array recovers the alert flag. The second command independently checks the exploratory rotation likelihood against dense integration on synthetic cases.

The [archival collector](archive10.py) and [custodian](prepare10.py) separate observations and draw keys from the scorer. With the original private archive in `ROOT` and a fresh folder on the GPU station designated `COPY`, use

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd research/round-ten/trial
# Custodian. Replay the established enrollment, raw files and draws.
python -BI prepare10.py replay "$ROOT"
# Scorer. Copy only inputs/, cases.json and lock.json from ROOT/anonymous into COPY.
python -BI search10.py "$COPY" "$STATION"
cmp "$COPY/seal.json" seal.json
```

`STATION` points to the installed station source matching the registered GPU code. A replay checks reproducibility. It cannot supply another independent experiment.
