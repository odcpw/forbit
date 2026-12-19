# Which star is actually dimming?

In the [previous timing test](../forward/), one TESS aperture accounted
for all three misses beyond 15 minutes. Two more visits now put the rapid
variation on a neighbouring eclipsing binary and the predicted transit
signal on HAT-P-37. **The source check worked on this known system.
The automated method lost sensitivity on recorded backgrounds and
remains experimental.**

![Measured TESS maps for two visits, with Gaia positions and fitted centres](field.svg)

The crosses come from fitting the images without a position prior.
The circle and diamond come from Gaia. The stars change orientation
on the detector between visits. Each panel shows the positive part of
one fitted map, scaled independently. The [signed measurements](field-result.json)
and [plot code](plot.py) are available.

## Two unseen visits of a known field

We used Gaia DR3 2133946877454121984, an eclipsing binary about 46
arcseconds from HAT-P-37. Its orbital period of about 0.435465 days
explains why there is strong power near half that period. We fitted
13 early transit centres in TESS sectors 26 and 40. We then
[published](https://github.com/odcpw/forbit/commit/656282f) a period
of 2.797442708 days, the epoch, the field and the pass conditions
before retrieving sectors 74 and 80. We excluded the previously studied
sector 82. See the [Gaia query, projection and image fits](Field.md)
and the [early clock](hat-clock.json).

Both later visits passed every check. The oscillation was within
0.086 pixel of the binary in each visit. The predicted dimming was
within 0.108 pixel of the planet host. Both signals were more than
two pixels from the competing position. These are distances, without
a calibrated localization uncertainty.

The numbers below are median absolute errors in minutes, with accepted
events in parentheses. Each extraction searched for event centres
without the predicted epoch. The separate missing-light image used
the prediction directly.

| Extraction | Sector 74 | Sector 80 |
|---|---:|---:|
| Pipeline aperture with pointing correction | 1.20 (6) | 1,623.45 (4) |
| Also remove binary harmonics | 1.58 (6) | 1.72 (7) |
| Separate eight stars and remove harmonics | 1.33 (6) | 1.73 (6) |
| Nearest host pixel, filtered | 2.57 (4) | 0.67 (3) |
| Remaining aperture pixels, filtered | 2.06 (3) | 2.25 (5) |

The large sector 80 offset is consistent with locking onto the wrong
dips. Harmonic filtering alone did about as well as the spatial fit
for timing. The value of the images here is identifying the sources.
The disjoint pixel sets share the telescope and its systematics.
These are two archival visits of one previously selected system.
They cannot validate an automated search across stars.

## Can the automated method recover a hidden transit?

We supplied a period and duration to **all** methods, even on controls.
We hid the phase and which star, if any, contained the signal. The
automated detector has to estimate the competing frequency itself.
A correct recovery locates the dip within a quarter of its duration
on a target injection. A trigger on a neighbour injection counts
against the method. See the [frozen protocol](Challenge.md), the
[projection and identifiability calculation](Separation.md) and the
[full scores](pixels.json).

| Blind simulation, 1,536 fields | Aperture | Time filter | Spatial + time |
|---|---:|---:|---:|
| Correct / 840 targets | 292 | 381 | **437** |
| Faint correct / 413 | 65 | 63 | **95** |
| Wrong phase / 840 | 186 | 21 | **3** |
| False alerts / 354 neighbour injections | 133 | 71 | **1** |
| False alerts / 342 nulls | 89 | 14 | **1** |

The original random draw produced an unusually high target count
(840, with 768 expected). We retained that draw. These class fractions
have no astronomical interpretation. Against time filtering the
spatial method gained 102 targets and lost 46. The one-sided paired
binomial probability under equal recovery was 0.0000024. All primary
simulation checks passed. However, the entire net gain came from
binary interference (+71). Smooth variability cost three and quiet
fields cost twelve. Across all interference types, pairs closer than
1.2 pixels lost eight. The spatial constraint amplifies noise when
the stellar images overlap.

## A harder test on recorded backgrounds

[Fresh, balanced injections](Transfer.md) used separate TESS sector 14
cutouts as additive backgrounds. Only the injections were new. We
applied the unchanged detector to 576 fields, including 288 targets.
The first attempt failed input checks before scoring. We recorded
that failure, required complete stamps before enrolment and committed
a new seed and roster.

| Recorded residuals plus simulations | Aperture | Time filter | Spatial + time |
|---|---:|---:|---:|
| Correct / 288 | 11 | **17** | 15 |
| Faint correct / 144 | 2 | **4** | 3 |
| Close correct / 144 | 3 | **6** | 2 |
| Wrong phase / 288 | 22 | 15 | **6** |
| Alerts / 144 neighbour injections | 11 | 9 | **4** |
| Alerts / 144 nulls | 21 | 10 | **7** |

[This test failed.](transfer.json) Spatial separation gained four
recoveries and lost six against time filtering. The reduced control
count came with more abstentions. With so few recoveries a difference
of two gives little evidence about which method is better.

We then [replayed the same cases](noise.py) to diagnose the low yield.
This is an exploratory calculation using the opened sample.
Each row below repeats all 288 target injections.

| Information supplied to each arm | Aperture | Time filter | Spatial + time |
|---|---:|---:|---:|
| Original synthetic images | 93 | 133 | 140 |
| Restrict to observed cadences | 93 | 131 | 136 |
| Also propagate measured errors, leave flux synthetic | 13 | 16 | 20 |
| Also add measured residual frames in shuffled order | 9 | 12 | 11 |
| Use the actual residual order | 11 | 17 | 15 |

[Most losses](noise.json) appeared when the measured uncertainties
entered the weights and thresholds. The error-only row deliberately
mismatches the flux and the noise estimate to isolate this effect.
Shuffling moves whole frames with their reported errors. Restoring
time order raised control alerts in the spatial arm from zero to
eleven in this one permutation comparison. The stress test superposes
noise from two scenes. These numbers cannot estimate TESS completeness.
A better next test would inject a fractional loss into the measured
light of an identified star with a measured pixel response and check
a precommitted range of depths and separations on new fields.

## Protecting weak candidates and future predictions

A [separate ranking model](Faint.md) trained on retired nominations
kept the same candidates and one slot per four systems. In 1,024 new
synthetic queues it selected 57 correct faint signals versus 41 for
the previous combined ranking. Correct overall rose from 490 to 513
and controls fell from 410 to 384. Wrong periods rose from 86 to 89.
The overall paired probability was 0.0318 against a required 0.01,
even though the faint comparison reached 0.00976. [The test failed.](faint.json)

The [prospective panel](../forward/Transits.md#prospective-panel)
retains its original clocks, including the fallback on HAT-P-37.
The new fit cannot overwrite an old forecast. Sectors 112–125 will
provide later observations as they become available. No changes were
made to discovery rankings, outreach or the broad search.

## Reproduce the results

[Methods](https://github.com/odcpw/forbit/commit/4255c03),
[seed commitments](https://github.com/odcpw/forbit/commit/d15d78d)
and [forecasts](https://github.com/odcpw/forbit/commit/259b72a)
preceded the two synthetic scores. The revised transfer
[roster commitment](https://github.com/odcpw/forbit/commit/171e577)
and [forecasts](https://github.com/odcpw/forbit/commit/49eb2ca)
preceded its scores. A single operator controlled the stages. These
records establish file integrity and ordering without independent custody.

Run from the repository root with the scientific Python environment.
Exact hashes can depend on the numerical environment. The transfer
recount verifies the anonymous predictions and regenerates the labels.
Rebuilding those images requires the station's private watch roster
and archived masters. The other two simulations regenerate from seeds.
The final two commands fetch four public TESS files, about 180 MiB.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
q=research/separation
python -BI "$q/challenge.py" recount --workers 4 | diff - "$q/pixels.json"
python -BI "$q/faint.py" recount --workers 4 | diff - "$q/faint.json"
python -BI "$q/transfer.py" score | diff - "$q/transfer.json"
python -BI "$q/plot.py" | diff - "$q/field.svg"
work=$(mktemp -d)
python -BI "$q/field.py" forecast "$work" --download | diff - "$q/hat-clock.json"
python -BI "$q/field.py" check "$work" --download | diff - "$q/field-result.json"
```
