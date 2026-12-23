# A withheld TESS return visit for 24 known planets

**14 of 24 met the fixed recovery rule.** Comparing only the 15 measurable cases would obscure the main loss. Eight hosts lacked coverage across all matched phases. One more, K2-19 b, lacked a usable early forecast. All 47 requested products arrived.

We fixed the [protocol and roster](https://github.com/odcpw/forbit/commit/8555c86b1375b0c5363e86617d642e74489e8718) before acquiring photometry. We [committed the forecasts](https://github.com/odcpw/forbit/commit/a24e992b46a2ba2c6f3085cf46f0dac299a0c0ec) before acquiring any later visit. The [measurement rule](Protocol.md) compares the predicted dimming with other phases of the same star using matched sampling. The result is a conditional check on known deep transits. These single visits do not establish the false-alarm rate on stars without transits, the sensitivity to unknown planets or a reason to change the detector.

The separate timing measurement succeeded on 22 hosts. Across these hosts the median of the per-host median absolute timing errors was **3.92 minutes**. This includes seven of the eight controls without matched phase coverage. We retained the original eight abstentions. The one scored loss, K2-29 b, had a timing error of 123.42 minutes. It remains a loss. A useful next test on other hosts would estimate the common sampling coverage from timestamps before opening the flux, with the coverage rule and all exclusions recorded in advance.

## What is locked

The [historical roster](roster.json) uses published orbital periods and durations through 2017. The 24 systems have 14 distinct later sectors. The median separation of the two visits is 27 sector numbers. Hosts share observing conditions, so individual transit counts and phase shifts must not be treated as independent trials. No star belongs to the [earlier forward study](../forward/roster.json).

1. At enrollment, [the reservation](reservation.sha256) locks the roster, protocol, software and library versions. The private audit includes archived target and field inventories, a local inventory of previously saved TESS product TICs and [a station snapshot](inventory.py) of visit and TICA tile positions. These checks cannot establish that no one has ever examined a pixel.
2. Only the first product per host can enter the [forecast](forecasts.json). A usable prediction needs at least two measured dimmings. The forecast fixes the epoch and retains the historical period. There is no second attempt with a different period if timing drifts.
3. Before requesting any later products, the runner checks the published forecast hash, every training receipt and all pinned code. Exclusive creation of a consumption record protects the original workspace against accidental re-reveal. An interrupted reveal retires the batch. A failed forecast stays in the denominator and does not trigger a test download.
4. The [scorecard](results.json) retains signed phase scores, common cycle counts, individual failures and a separate timing comparison. Missing measurements do not count as evidence of no transit. The runner has no path to update a production decision.

These are operator-controlled commitments, not independent custody. A file hash detects changes relative to a trusted earlier copy. It cannot prevent someone creating another workspace or opening public photometry separately.

## Verification

Run `python -BI research/reserve23/reserve.py recount` from the repository root to check the recorded totals, frozen software and forecast chain offline. With the original private directory and recorded environment, run `python -BI research/reserve23/replay.py PRIVATE` to verify file identities and recompute training and withheld results. Only the latter reopens photometry.

For a new cohort, allocate a new study directory and private archive. Update prior exclusions, including all previously reserved TICs and every failed attempt. The enrollment inputs are the forward-study inventory, target lists and MAST manifests, and the private directory containing `active.json` and `seen.txt`. Reserve by metadata with `enroll.py HISTORY MANIFESTS PRIVATE`. Freeze the new roster and protocol digest from `reserve.py seal` before invoking `reserve.py forecast PRIVATE PROTOCOL_SHA`. Commit the resulting forecasts and their digest before `reserve.py reveal PRIVATE FORECAST_SHA`. Keep FITS products and private inventory files outside Git. The original runner refuses a completed cohort.
