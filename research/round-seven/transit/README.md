# Searching K2 light curves with both transit periods hidden

**Blind injection test, 15 December 2026. The guarded measurement failed both requirements.** On 1,050 new K2 backgrounds it recovered 36 more planted pairs cleanly, but triggered reviews on 54 additional stars in the controls. Neither method met the review limit. No detector or object was promoted.

[Predeclared design](Protocol.md) · [Input commitment](lock.json) · [Decisions sealed before unblinding](https://github.com/odcpw/forbit/commit/05a5cb2772f6b0fa65366fb85e4d59a13ca76b8e) · [Results by campaign and omission](result.json)

## What counts as success?

Both methods received the same two candidate periods, estimated from the light curve alone. Each could issue one alert per case. A correct recovery required both periods within 0.1% of their true values and both mid-event times within half a transit duration at the reference epoch. A **clean recovery** also required the method to stay silent on three controls made from the same star. The guarded fit excludes samples near the primary before estimating the second dip. The separated fit rejects overlapping events but retains those samples when estimating the local baseline.

| Outcome | Separated | Guarded | Separated per million | Guarded per million |
|---|---:|---:|---:|---:|
| Correct pair | 642 | 735 | 611,429 | 700,000 |
| Incorrect pair alert | 20 | 31 | 19,048 | 29,524 |
| Clean recovery | 559 | 595 | 532,381 | 566,667 |
| Alert with primary alone | 26 | 86 | 24,762 | 81,905 |
| Alert on untouched star | 13 | 14 | 12,381 | 13,333 |
| Alert on simulated binary | 121 | 132 | 115,238 | 125,714 |
| Hosts with any control alert | 138 | 192 | 131,429 | 182,857 |
| Alerts across all 3,150 controls | 160 | 232 | 50,794 | 73,651 |

All rows except the last use 1,050 as denominator. The clean rates are 53.24% and 56.67%. These are recoveries per planted system under a shared search budget. The methods exceeded the review budget, so there is no defensible yield comparison at that budget. The sky frequency of these signals is unknown. Do not multiply these rates by the live catalogue size to predict discoveries.

The guarded fit gained 81 clean recoveries and lost 45. The registered upper bound for the gain test was 0.192, above 0.025. The control count was **192 against a maximum of 12**. The safety calculation returns the uninformative bound 1 outside its useful range. With each campaign removed in turn, 158–172 control hosts remained against a limit of nine. Two of those seven subsets passed the gain test. None passed both. The prospective 95.87% power floor assumed at least 6% gains, at most 1% losses and at most 0.2% control hosts per campaign. Those assumptions did not describe the observed experiment.

## Where the extra reviews came from

These [diagnostics](diagnostics.py) were chosen **after** opening the key. They cannot change the decision.

- All 138 control hosts flagged by the separated fit also triggered the guarded fit. Of the 54 additional hosts, 42 triggered only on primary-alone cases, seven on primary and binary, three only on binary and two only on untouched data.
- The [private prediction replay](breakdown.json) checked the saved period estimates against their public commitments. Of 132 guarded binary alerts, 103 included the planted period and half that period within 0.1%. Only one of 86 primary-alone alerts had that pattern. The companion period in 85 of those 86 was neither half nor double the matched primary. The data cannot distinguish every residual astronomical signal from an artifact.
- On exact 2:1 planted systems, clean counts were 51 versus 46 of 103. Near 2:1 they were 53 versus 53 of 112. In the freely sampled group they were 455 versus 496 of 835. A blanket harmonic veto risks rejecting real pairs. The separate possible-alias flag in the main ledger marked four versus seven incorrect pair alerts.

A useful next test would fit a single periodic signal, an eclipsing binary and two independent periods on the same early observations. Compare their predictions on withheld times, including well-observed windows where the binary predicts a dip and the pair does not. Track missing coverage separately. This needs an independently frozen detector, a new sample and a new power calculation. Exclude all seven campaigns from future claims of transfer to unseen campaigns.

## What was hidden

The [protocol](Protocol.md) was public before simulation. We [bound the complete generator and the previous exclusion list](https://github.com/odcpw/forbit/commit/d0b3c67) before any draws. The [case commitments](https://github.com/odcpw/forbit/commit/1cfbedf) preceded scoring. The scorer saw only time in days from each series' first usable observation and normalized flux. It used neither the period nor the phase nor the duration of either signal. Both methods shared a single CUDA search for the strongest clock and another on the masked remainder. CPU Astropy box least squares refined each maximum. The [round-six measurements](../../round-six/transit/README.md) then used the resulting clocks and the K2 cadence. Only the method for measuring the second dip differed. A weaker candidate outside the top choice has no way to advance under this search.

All 1,540 [K2 light curves](https://archive.stsci.edu/k2/download_options.html) arrived. We verified the 32-bit one's complement checksum over the original bytes of each padded header and data unit following the [FITS checksum convention](https://fits.gsfc.nasa.gov/registry/checksum/checksum.pdf). These products carry CHECKSUM without a separate DATASUM. The simple library helper failed on valid extensions. Direct byte checks, including headers, passed. Of the 1,540, sampling excluded 64, position history or field rules excluded two and the neighbor check excluded six. Another 418 were surplus. The first 150 eligible hosts from each of seven campaigns entered.

The experiment uses 1,050 host groups. Their four scenes share the same real background. Untouched curves can include genuine astrophysical variability, so their alerts measure review load. A passing single or eclipse control also counts against the method, even if the other controls on that star do not pass. Rates per million are linear rescalings of these small samples. They cannot establish performance at one-in-a-million rates. All conclusions condition on these particular backgrounds and the planted distribution.

## Public verification

With the [scientific Python environment](../../round-four/README.md), run these commands from this directory

```sh
python -BI outcome.py
python -BI diagnostics.py
```

The verifier checks the source, ballot and assignment commitments, recomputes period and timing matches in both orders, and recalculates every registered condition. [pairs.jsonl](pairs.jsonl) has one anonymous entry per star. The first array holds the campaign, period-ratio group, two synthetic clocks and four opaque tags. The second holds decisions in pair, single, untouched, binary order. The first bit records the separated vote and the second the guarded vote. Only the pair includes relative candidate clocks, with the other clocks committed by digest. An empty prediction indicates that neither method alerted. A possible alias means an incorrect accepted pair involved a period near half or double *either* true period. The coincidence can be incidental, particularly at exact 2:1. These flags do not count all incorrect proposals.

The public ledger verifies the recorded decisions against the released simulated answers. Roster and raw light-curve provenance require private files. Procedural blinding within one project cannot rule out an adversarial operator using file order or common samples. Each call to the frozen detector receives a single anonymous scene and the search function. It receives no true clocks. There was no external custodian.

## Custodian replay

The [collector](acquire.py) uses HTTPS, a frozen target order, and public lists as plain text. The original study directory contains the campaign lists, salt, private observations, receipts, exposure checks, drawing keys and separate anonymous inputs. Preserve all these records privately. New random downloads are a different sample. The exact replay needs the original [round-five](../../round-five/README.md) and [round-six](../../round-six/README.md) private reserves and the refreshed station and ground-control snapshots. Use the [scientific Python environment](../../round-four/README.md). To recheck all original inputs, run

```sh
python -BI replay.py "$FIVE" "$SIX" "$SEVEN/transit"
```

For the full GPU replay add `--station "$STATION"` with the station code directory containing matching [gpu.py](../../../station/gpu.py), [fold.cu](../../../station/fold.cu), its usual runtime dependencies and access to the GPU. This uses the existing CUDA lock. The recheck runs in a new temporary directory and requires the original draws and all original input hashes. It cannot create new evidence.

Use [replay.py](replay.py) for reproduction. The original generation command printed a digest before JSON converted integer campaign keys to strings. This changes canonical sorting for campaigns 12 and 15, so the frozen generator's direct in-memory equality check in its replay mode is unsuitable. The published lock and scorer use the saved JSON. We checked the two orderings and the replay tool normalizes key types before comparison. No sample, label or measurement was changed.

The public diagnostics command checks changes in control-host membership. For the additional period breakdown, the custodian can check the committed predictions with

```sh
python -BI diagnostics.py --anonymous "$SEVEN/transit/anonymous" | cmp - breakdown.json
```
