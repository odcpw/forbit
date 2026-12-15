# New telescope backgrounds before any new labels

[Protocol](Protocol.md) · [Planned effects](plan.json) · [Archive selection](enroll.py) · [Trial runner](trial.py) · [Admission](../admission.json)

A comparison on [previously seen injections](../adaptive/README.md) suggested that correcting the second event directly may improve recovery. This challenge isolates the correction against a strong comparator using the same separated events. It does not select the best of several masks. The hypothesis was fixed in local Git commit `287830c` before downloading the new observations.

## Result on 15 December 2026

**Stopped before generating hidden signals.** All 1,152 distinct files were retrieved (1,299,234,240 bytes). The position rule excluded 834, then 7 more failed the sampling requirement. Only 311 qualified, 73 short of the registered 384. Under the original effect assumptions the joint power lower bound at 311 would be 79.33%, below the 90% requirement. We ran the actual generation command and confirmed it rejected the roster before creating a seed, label file or challenge input. There are no blind scores for this release.

The position rule is a conservative design choice. A rejected position does not prove that the photometry is contaminated. This shortfall motivates counting independent positions and coverage from metadata across several new observing runs before allocating another trial. The current selection has been inspected for eligibility only. Do not silently extend this roster or relax the angular separation.

## Inputs and verification

Use the [NASA CoRoT exoplanet time series](https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/CoRoT_exo_index.html) via the pinned list in round three. After restoring the earlier FITS inputs, run `python -BI enroll.py` from this directory to fetch the selected LRc03 data. The code only parses the archive list. FITS files go to `COROT4_CACHE`, by default `~/.cache/forbit-round4`. The prior cache is set with `COROT_CACHE`. Do not put either in Git. The [receipts](sources.json) record every attempt, failure, neighbor exclusion and coverage outcome. A missing source or changed digest prevents a matching replay.

The protocol uses well separated sky positions as a practical independence check. Shared instrument effects remain possible. The [power calculation](../Power.md) is conditional on the specified effect and within-run model. A repeat of the same data is a reproduction exercise only.

The acquisition command can finish with insufficient support. The enforced admission check is in `trial.py generate` and is repeated at scoring. A blocked run has no generated labels or anonymous decisions. No station action or communication is attached to this experiment.
