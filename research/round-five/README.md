# fOrbit research 05 · What observations can we hold out?

**15 December 2026 · Archive collection only.** We acquired new observational material for three questions from [round four](../round-four/README.md). The figures below count coverage after the prior-use check. No detector was evaluated, no new blind trial started and no method qualified for promotion. All observations are archival.

| Question | Material after exclusions | What still blocks a blind result |
|---|---|---|
| [Can we recover a second transit?](transit/README.md) | 443 CoRoT stars in seven new runs. Each provides at least 75 days of usable coverage. | Freeze a new multi-run design and check power with shared instrument errors. The original LRc03 experiment stays closed at 311 of 384. |
| [Which star dimmed?](physical/README.md) | 50 planet hosts with 5,126 Keck survey velocities and 372 candidate binaries. Separately, [1,877 TESS difference images](blends/README.md) cover 353 other targets. | Establish independent event identities, source positions and phase coverage. Catalogue labels alone cannot adjudicate a host. |
| [Can two nights support a moving object?](motion/README.md) | 13 Pan-STARRS1 fields, each with three usable images on each of two nights. The 26 dates are disjoint. | The ZTF archive query failed. This is a separate instrument sample with a limited field of view. It adds zero validation blocks to the ZTF study. |

## What changed after checking the history?

* **Transits.** All 448 stars met the time-series checks. Five were close to previously recorded positions elsewhere in the observatory. The smallest retained run has 61 stars, leaving room for 427 in a balanced design. Applying the [old power assumptions](../round-four/Power.md) to 427 independent hosts gives an illustrative 92.53% joint lower bound. Seven shared observing runs can invalidate that independence assumption. The calculation neither enrolls the stars nor estimates discovery probability.
* **Attribution.** The velocity sample lost 19 of 441 hosts. A separate direct LAMOST lookup yielded 406 dated records for 321 retained binary candidates. Only 57 have two or more dates, and none has eight. The catalogue and this lookup can share spectra. Of the original 16 targets in the TESSCut pilot, 12 remain, with 21 sector cubes and 12 Gaia fields. Nine have two rotated views with timestamps near a nominal event. Exclude the other four from later tests of this material.
* **Event images.** Of 571 proposed hosts, 104 overlapped a prior reservation, one product was missing, 23 events did not match and three had too few sectors. Of 440 with multi-sector coverage, 84 failed the sky mask or history check, and three already appear in the velocity sample with matching TIC and position. Count them once. The remaining reference groups contain 149 eclipsing binaries, 75 nearby eclipsing binaries and 129 planet hosts. There are **zero independently adjudicated trial cases**. The [physical plan](../round-four/physical/plan.json) requires 150, 150 and 2,000 respectively.
* **Motion.** We retrieved 244 single-exposure cutouts across 32 proposed pairs. Thirteen pairs passed the six-frame geometry check. At 1, 2 and 4 arcseconds per hour, respectively 13, 10 and 4 fields supported at least one sampled straight path. None supported a path at the tested rates of 8, 16 or 32 arcseconds per hour. Larger images or different cadence would be needed for fast objects. Coverage says nothing about sensitivity at a given magnitude.

The [aggregate record](summary.json) includes hashes of private ledgers. Keep the full history of attempted fields and held subjects for future overlap checks. Several files were retrieved before the broader history was available, including [27 earlier reserved products](blends/README.md). Record those accesses if revisiting that reservation. Previously scored inputs, exposed labels, and calibration examples cannot become fresh evidence by replaying them.

## Reproduce the audit privately

The audit needs an existing station and its prior benchmark, the [round-four Python environment](../round-four/README.md), and the observation files. The public code lets other operators gather their own sample. The exact host list, keys, reference labels, sky positions and raw files are intentionally omitted. A new random selection or a newer station snapshot will yield different counts.

From this directory, set `HOST` to the station and `PRIVATE` to a fresh directory outside the checkout. Capture the sky history once. Never overwrite an existing snapshot.

```sh
umask 077
mkdir -p "$PRIVATE"
test ! -e "$PRIVATE/history.json" &&
  ssh -o BatchMode=yes -o StrictHostKeyChecking=yes "$HOST" \
    'cd ~/.local/share/forbit/station && ~/.local/opt/forbit/.venv/bin/python -BI -' \
    < exposure.py > "$PRIVATE/history.partial" &&
  mv -n "$PRIVATE/history.partial" "$PRIVATE/history.json"
```

Use the four linked collection guides with `$PRIVATE/transit`, `$PRIVATE/physical`, `$PRIVATE/blends` and `$PRIVATE/motion` as their respective roots. Include the prior position file, eight pilot targets per group and the DR11 lookup for the physical sample. The separate motion history belongs in `$PRIVATE/motion/history.json`. The combined command reruns all four offline checks before reporting totals.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -BI audit.py --root "$PRIVATE" > "$PRIVATE/coverage.json"
# Only on the original saved inputs
cmp "$PRIVATE/coverage.json" summary.json
```

The cross-check excludes previously reserved TICs, a broad Kepler footprint and positions within 360 arcseconds of the saved station and research history. It also separates the velocity and image samples from CoRoT and from one another. The CoRoT collection itself requires more than 180 arcseconds between stars. Motion applies its own field and date rules and reports proximity to the other studies. These are conservative spatial checks on a snapshot. They cannot rule out shared calibration errors, proper-motion mismatches or use in external catalogues. Refresh the overlap check before any future enrollment, preserve the original evidence and require a separately registered, adequately powered blind pass before considering adoption.
