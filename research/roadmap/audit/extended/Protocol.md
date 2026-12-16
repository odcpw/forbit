# 17 · Shadow review for long-period signals

The historical CPU control route was triggered by a clean short-period fit
at ≤25 days. A different extended fit could pass without that review.
Estimate how the current secondary-eclipse check behaves **conditional on a
matched, clear 60–200 day extended result**. This is a diagnostic on previously
opened artificial injections over real Kepler data. No live gate changes.

Use the same cutoff and vetted version as the [control history](../controls/README.md).
Require a planted binary or planet, a completed search, a passing result,
a flag-free extended path within 0.02% of the planted period, and no
previously subtracted known planets. There is one trial per host. Within
each class take the lowest 48 SHA-256 values of `long-review-17/` followed
by the archived raw file digest, or all if fewer. No replacements.
Keep the two classes separate. Do not infer prevalence from the sampling ratio.

Retrieve the exact original byte ranges. Rebuild the injection before any
quality masking. Fit epoch and duration with Astropy at the **recorded**
extended period using only early quarters, the original six durations and
oversampling. Compare early and late event counts, depths, errors and
signal-to-noise against the archive including the single-late-event rule.
Require agreement after recorded rounding, with at most 0.01 difference
in each numerical field. Missing files or disagreements stay unresolved.

Apply the current unchanged vetting code at this clock. Count flagged,
incomplete and clear for each class, separating secondary and aperture
flags. For binaries distinguish full, partial and geometrically absent
occultations. For detected secondary flags also test the same period, epoch
and duration on the same host with only the primary added. A repeated flag
there cannot be uniquely attributed to the added secondary. Check one
late event separately. Treat all outcomes as workload or sensitivity
diagnostics. Neither an unflagged binary nor a flagged planet constitutes a
physical classification of its real background star.
