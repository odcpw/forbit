# One early visit, one untouched return

This control experiment tests whether a forecast can recover **known** deep transits in withheld photometry. It cannot confirm the source of an unknown signal or promote a method. A host is one unit. Repeated events on one host and stars on a shared detector are not independent trials.

## Reserve before opening the flux

Use the [historical single-reference PS metadata and coverage through sector 96](../forward/Transits.md) from the earlier study. No transit midtime from any catalogue. Take the last eligible pre-2018 reference per host. Require at least 5.2 transit durations per orbit. Exclude earlier inventory TICs, local TESS product TICs, the entire previous 27-host timing roster, positions within six arcminutes of recorded exposure positions or one another, and known field centres within 24 arcminutes. Include a snapshot of live visit and tile positions. This best-effort check cannot rule out unrecorded exposure, including neighbouring pixels.

Use the first and last listed sectors at least 12 sector numbers apart. Freeze up to 24 eligible hosts in ascending SHA-256 order of `reserve23/TICNUMBER` without replacing failures. Save the source and software fingerprints, roster and exact scoring rules before any photometry. Lock the first-visit hashes, successes, failures and all forecasts before requesting any held-out light curve. The operator controls both stages. Blindness here concerns withheld flux within fOrbit, not unknown planetary identities.

## Fixed scoring

Use the previous checksum, identity, time, quality and coverage checks for two-minute SPOC light curves. On the early visit use the [existing independent event measurement](../forward/transits.py) at the historical period and duration. Require two fitted events and an unambiguous cycle count within one quarter of a period. Keep the period fixed. Predict from the median of event centres shifted back by their integer cycle counts. No later epoch fit enters the scores.

In the reserved visit require a gap of more than 240 days. Test the frozen clock against evenly spaced phase shifts with K = min(8, floor(period / (2.6 × duration))). In each cycle compare the central 0.5 durations to the mean of two flanking windows of the same width centred one duration before and after. Match native sampling by using identical two-minute offsets for all phases and all three windows. Require at least 70% coverage of those offsets, at least five samples per window and two common cycles. Score the median over cycles of the difference of the flank and centre medians, in parts per million. Index zero is the forecast. Count a recovery only for a strictly positive unique winner at index zero. Retain unscoreable cases in the denominator. A phase rank is diagnostic. Real noise, phase-dependent sampling and secondary eclipses need not be exchangeable.

As a secondary diagnostic, independently locate held-out events without using the forecast. Report per-host median absolute timing error for at least two measurements using the same cycle convention as the earlier study. Its measurement failures do not veto the primary phase comparison. Missing archives, unusable coverage and weak early fits are reported separately. No catalogue discovery, survey-wide false-alarm rate or change to production is inferred.
