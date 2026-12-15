# A separate CoRoT transit reserve

This collection prepares backgrounds for future tests. It never generates a signal, evaluates a detector, opens a label or promotes a method. The [LRc03 experiment](../../round-four/blind/README.md) remains closed at 311 eligible stars. None of its targets supplement the new sample.

## Collection on 15 December 2026

All **448 observations** passed the sampling rule (64 per run, 415,641,600 FITS bytes). Each host supplied 1,351–3,394 usable triples spanning 77.35–148.27 days. A separate check of FITS header coordinates found a minimum separation of 183.34 arcseconds between new stars and 890.04 arcseconds from the 1,345 prior positions, including the format check. The seven runs did not overlap in time. The shortest gap between their observations was 4.60 days. These are coverage results. No recovery measurements were made.

## What is independent?

We select 64 different stars per observing run in LRa03, LRa04, LRa05, LRc04, LRc05, LRc07 and LRc08. The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_CoRoT.html) supplies the original CoRoT summary tables, file lists and N2 monochromatic FITS files. Its per-run lists contain later runs absent from the earlier bulk index. We parse file names as text and construct HTTPS requests ourselves.

* Before selecting a star, exclude **every prior catalogue ID** in IRa01, LRa01, LRa02, LRc01, LRc02 and LRc03. Confirm the previous two source lists are covered. Also exclude the complete right ascension and declination bounds of each old run, expanded by 0.06° in each direction. These fields are near the equator and do not cross the coordinate wrap.
* Restrict to declared 512-second exposures and spans of at least 75 days. Order by a private randomly salted filename hash within each run, alternating runs. Keep unique hosts more than 183 arcseconds from every earlier selection. Require FITS coordinates within one arcsecond of catalogue positions, leaving over 180 arcseconds after allowing for both errors. Fix the full roster before transferring a light curve. Record failures without filling their places.
* Verify the science table, available checksums, target ID, run, exposure and sky coordinates. Some historical headers use nonstandard NaN values in ancillary magnitude or colour cards. We leave them untouched. Apply the [previous extraction rule](../../round-three/blind/population.py) for good consecutive triples, requiring at least 1,200 triples spanning at least 75 days. Retain coverage counts only. No variability, transit depth, catalogue classification or detector output enters selection.

The independent sampling unit for a host-level test is a **single star**. Shared backgrounds and instrument errors can still correlate stars within each observing run. These are archival data with disjoint positions from the earlier CoRoT experiments. There is no evidence that all stars are unseen in other surveys. Use the run identifiers for grouped analysis, plan sensitivity to within-run correlations and freeze the exact new protocol before any injections. This collection does not resolve power or prove discovery effectiveness.

## Collect and check

Use the [round-four Python environment](../../round-four/README.md) and a private directory outside the checkout. From this directory run

```sh
python -BI collect.py --root "$HOME/.cache/forbit-corot-reserve"
python -BI collect.py --root "$HOME/.cache/forbit-corot-reserve" --check
```

The first command downloads metadata, saves a private selection and retrieves the selected observations. It uses four transfer workers, bounded retries and fixed response size limits. The second recomputes the selection and validates the observations offline. A cache with an inventory is checked in place. If transfers are interrupted before a ledger exists, rerun the first command against that directory to resume. A new directory makes a new random selection and can overlap other private reserves. Do not combine them without comparing every ID and position.

Keep the entire directory private. The roster salt, positions, file names, observations, SHA-256 receipts and per-target availability belong there. A saved roster supports reproduction by the custodian. A separate participant can audit the selection algorithm and gather a different sample.
