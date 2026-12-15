# Recovering a second transit when the first can distort the fit

**Blind injection test, 15 December 2026.** The guarded measurement recovered 807 of 1,050 planted pairs (76.86%). The separated-event comparator recovered 683 (65.05%). The gain was **11.81 percentage points**. All seven checks that omitted one observing run also passed. Both methods accepted zero of the 1,050 matched singles. This supports the measurement step at supplied orbital clocks on these backgrounds. No candidate was discovered or promoted.

## How the methods differ

A secondary transit can have its centre well clear of the primary, yet the data around it can include part of the primary. Those samples can change an estimate of the local baseline. Both [methods](../../round-four/adaptive/standalone.py) require a repeating primary and keep secondary cycles with separated centres. The guarded version also removes samples near possible primary transits, re-estimates noise and remeasures the secondary on the clean series. It can lose coverage. Both methods use the same 16 phase comparisons, and neither requires the other to succeed first.

The [simulation](../../round-three/blind/population.py) plants a primary with a nominal depth of 0.9–3.5% and a secondary of 0.2–0.9% with different clocks. For each star it also supplies a matched case with only the primary planted. Natural stellar activity, real dips, instrumental noise and the cadence remain in the background. One recovery means accepting the paired case and rejecting its matched single. Synthetic clocks and widths are supplied with offsets built into the injection model. No search over unknown periods was performed. The trial says little about substantially shallower planets.

## Results

| Run | Stars | Separated | Guarded | Gains | Losses |
|---|---:|---:|---:|---:|---:|
| LRa03 | 150 | 104 | 119 | 15 | 0 |
| LRa04 | 150 | 64 | 85 | 22 | 1 |
| LRa05 | 150 | 85 | 103 | 18 | 0 |
| LRc04 | 150 | 99 | 117 | 18 | 0 |
| LRc05 | 150 | 100 | 122 | 22 | 0 |
| LRc07 | 150 | 123 | 134 | 11 | 0 |
| LRc08 | 150 | 108 | 127 | 20 | 1 |
| **All** | **1,050** | **683** | **807** | **126** | **2** |

[All calculations and omissions](result.json) · [Predeclared test and power bound](Protocol.md)

The upper bounds on the one-sided p-values were 2.60 × 10⁻²² for a positive net gain and 6.13 × 10⁻¹⁰ for single acceptance below 2%. All eight comparisons had to pass both limits of 0.025. Even the smallest net gain after omitting one run was 102 out of 900. The overlapping checks support one joint conclusion. The run rows are descriptive. For zero single acceptances the one-sided 97.5% upper bound on the average conditional rate is 1 − 0.025^(1/1050), or 0.351%, by the arithmetic–geometric mean inequality. This is a diagnostic for these synthetic singles only. A survey will try many more clocks and must measure its own alert rate.

## Before opening any labels

We [registered the design](https://github.com/odcpw/forbit/commit/14dac24) and continued the [previous selection](../../round-five/transit/README.md) from 448 to 1,225 backgrounds using the same private salt and catalogue snapshots. All 777 additional downloads passed coverage. The updated history check held 18 of the 1,225. The first 150 eligible hosts per run entered, leaving 157 outside the experiment. The separate LRc03 trial remained closed. We verified 1,050 unique IDs and the inter-host separation rule. Each background received one independently seeded pair of scenes.

Power was assessed conditional on fixed observation files, allowing unequal host probabilities. Under the specified per-run averages the joint lower bound was 95.87%. Reducing the assumed gain from 6% to 5% lowers that bound to 60.63%. These describe the planning guarantee under different assumptions. They are unrelated to the probability of finding a planet. The trial has no inference over randomly sampled observing runs.

The public history records the [method lock](https://github.com/odcpw/forbit/commit/ec99cc8), [input and hidden-label commitment](https://github.com/odcpw/forbit/commit/19b45d5), [anonymous decision commitment](https://github.com/odcpw/forbit/commit/8db79b8) and [opened results](https://github.com/odcpw/forbit/commit/bca55e1) in order. This is procedural blinding within one project. The scorer used only one scene's arrays per decision. A different program with filesystem access might infer pairings from creation order or shared samples. There was no outside custodian or adversarial isolation. We separately checked the digest of the 1,355 prior positions against the round-five roster on both machines. A second machine regenerated the data from the same private inputs and reproduced all decisions and results byte for byte. This is a reproducibility check.

## Replay and limits

The acquisition and scoring code were frozen before the first hidden case. The [input commitment](lock.json) binds the exact source code, roster, simulation seeds, anonymous arrays and label assignment. The [decision commitment](sealed.json) was published before opening the assignment. [Public votes](votes.tsv) contain random case tags, matched roles and two bits per decision. The first bit is the separated method, the second the guarded method. A one means the method accepted that scene. Each method earns its own recovery by accepting the pair and rejecting the matched single. No actual CoRoT IDs, raw light curves, rosters or simulation seeds are in the release.

With the [round-four environment](../../round-four/README.md), run from this directory

```sh
python -BI design.py
python -BI validate.py
```

The first command recalculates planning sensitivity. The second verifies the public commitments to labels, votes and methods, reconstructs the paired counts and checks every gate. Public totals can be verified without access to the station. Checking the underlying FITS and the generation of each vote requires the original private inputs.

For the custodian, `FIVE` denotes the frozen round-five archive and `WORK` the private transit directory with the 777 additional observation requests, acquisition receipts and original draws. Its parent holds the refreshed station position snapshot as `history.json`. Set numerical library thread counts to one for reproduction.

```sh
python -BI expand.py "$FIVE" "$WORK" --check
python -BI trial.py replay "$FIVE" "$WORK"
```

The replay regenerates every input using the original draws, runs the anonymous scorer as a separate process and compares the result files byte for byte. It cannot create fresh evidence. For the original acquisition we took the [station snapshot](../../round-five/exposure.py), ran `expand.py` without `--check`, then ran `trial.py generate`. The scorer received only the anonymous directory via `score.py`. After committing the decisions, `trial.py reveal` joined the key to the votes. A second generation in the same work directory is refused. Never use these backgrounds again as an unseen test of this comparison.
