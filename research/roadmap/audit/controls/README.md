# 17 · Which planted binaries get through review?

**Two limits matter.** On the historical Kepler controls the automated
review measured no confirmed-period outcomes for the longer-period
injections. Among 55 short-period impostors with geometrically possible
occultations that already cleared review, supplying the true secondary clock
triggered the existing repeat rule on only two. Changing the width too
triggered it on five different cases. These are measurements on spent
synthetic controls over real light curves. They cannot establish a false
alarm rate on the sky.

## Where the measurement stops

Use the [previous control audit](../../../round-three/controls/README.md)
cutoff of 15 December 2026 at 16:03:24 UTC. We counted one binary injection
per star across seven software versions. Of 10,041 injections, 389 lacked
a search or an eligible injection. Six versions (1,734 enrolled) lacked the
extra vetting stage. The seventh (`a0b46f48…`, 8,307 enrolled) recorded it.
All seven sets of stage totals agree with the original operator export.
The [full counts](summary.json) retain each version separately.

| Version and injected period | Eligible | Passed any screen | Passed with matching path | Any CPU result | CPU review | Review at injected period |
|---|---:|---:|---:|---:|---:|---:|
| Earlier six, ≤25 days | 953 | 783 | 577 | 620 | 480 | 477 |
| Earlier six, >25 days | 709 | 578 | 543 | 1 | 0 | 0 |
| With vetting, ≤25 days | 4,761 | 4,036 | 2,995 | 3,144 | 2,391 | 2,382 |
| With vetting, >25 days | 3,229 | 2,603 | 2,411 | 19 | 6 | 0 |

The two middle measurements overlap. A passing simulation can have a
primary, masked or extended path with no flags and period within 0.02% of
the planted clock. The [CPU route](../../../../station/calibrate.py)
requires an unflagged ordinary selected period at most 25 days and
searches again. The threshold applies to the fitted period, while this
table groups by injected period. A path match does not guarantee a CPU
job or a matching period there.

Among the 2,411 longer-period passes with a matching path in the vetted
version, **2,409 never received a CPU result**. Both remaining cases were
reviewed at another period. Their extended path had matched the injection.
Long-period physical vetting is unmeasured here. The automated controls
end before pixel checks and private review.

## Why a surviving binary can fool the secondary check

Of 2,382 shorter-period matches in the vetted version, 2,150 were flagged,
29 were incomplete and 203 cleared. The injected geometry explains part
of the selection. The counts below apply to that version at ≤25 days.

| Occultation geometry | Eligible | Passed any screen | Any CPU result | Review at planted period | Clear at that period |
|---|---:|---:|---:|---:|---:|
| No overlap | 212 | 158 | 154 | 149 | 148 |
| Partial only | 914 | 765 | 618 | 465 | 35 |
| Full possible | 3,635 | 3,113 | 2,372 | 1,768 | 20 |

The no-overlap group is 212 of 4,761 eligible injections and 148 of 203
survivors. The next check is conditional on the remaining 55. We fetched
248,734,080 original FITS bytes from the public archive and verified the
digest for every input. We reconstructed the injected light curves,
held the recorded CPU period fixed, refitted its duration and epoch on
quarters through Q11 and reproduced every archived aperture and secondary
diagnostic and disposition exactly.

All 55 had some modelled secondary attenuation in **both** windows on
quality-selected measurements before the primary exclusion. One case lost
all 1,165 such cadences to that exclusion. For each case we retained the
same primary mask, early and late split, and [review rule](../../../../station/vetting.py).
An early score of at least 6 and late score of at least 3 must coincide
on the same star. Missing either measurement counts as unavailable.

| Secondary box on the 55 cases | Both | Early only | Late only | Neither | Unavailable |
|---|---:|---:|---:|---:|---:|
| Recorded clock and width | 0 | 4 | 14 | 37 | 0 |
| Injected clock, recorded width | 2 | 3 | 16 | 32 | 2 |
| Injected clock and model width | 5 | 2 | 13 | 30 | 5 |

We used the injected orbital period and nominal BATMAN superior conjunction.
The model width is the full width at half maximum of the exposure-integrated
secondary over a uniform orbital grid with steps no larger than one minute.
It can differ from the width that maximizes statistical power. The two and
five successes are disjoint. All seven came from the 38 cases whose original
selected phase already fell near the predicted conjunction under the
[earlier phase check](../../../round-three/controls/audit.py).
The other 17 yielded no repeat with either intervention.

For each box we repeated the measurement on the same observations with
only the primary injected, keeping both box placements fixed while
recomputing the sample and noise estimates. No available primary-only
measurement repeated (0/55, 0/53 and 0/50 respectively). The controls
share data and were selected by the original binary outcome.

**Decision.** Do not promote a revised phase or width rule. This diagnostic
uses hidden truth and quantifies two very specific changes. It gives no
upper bound on other searches. For longer periods, measure the vetting
stage directly on a separately selected set, and keep incomplete outcomes
explicit. For the non-occulting combinations, a second physical observable
is necessary to resolve otherwise identical flux predictions.

## Reproduction

From this directory with Python 3.11 or newer, run the public recount
without network access.

```sh
python -BI summary.py | cmp - summary.json
```

[history.json](history.json) stores count, version, period group and,
where eligible, geometry, screen pass, matching unflagged path, CPU status,
period match and vetting status. [boxes.json](boxes.json) contains one
anonymous row per replay. Each row gives geometry, prior phase check,
sample counts before then after masking (early then late each time),
then the three pairs of scores on the binary and its primary-only twin.
A null score is unavailable. No star identifiers are in these tables.

The private replay needs NumPy 2.5.5, Astropy 8.0.3 and batman-package
2.5.3. Set `PACKET` to the private directory containing `ledger.json`
and the 55 original FITS extracts. Run

```sh
python -BI history.py "$PACKET" | cmp - history.json
python -BI replay.py "$PACKET" | cmp - boxes.json
```

For authorized operators with an original station, `retain.py` reads
the trials table in batches of up to 500 and verifies the seven version
manifest digests. Run from the station data directory and redirect standard
output to the private ledger. `python -BI collect.py "$PACKET"` checks or
retrieves the necessary inputs via the previous KBONUS reader. An archive
change or mismatch stops the replay. Keep this ledger and the retrieved
light curves private.
