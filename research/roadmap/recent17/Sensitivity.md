# A second telescope, but enough light?

The two positions are only 1.05–1.12 TESS pixels apart. We matched
each to a single Gaia DR3 and TIC v8.2 entry within one arcsecond.
The [catalogue prediction](spatial-lock.json) puts **2,858 times**
as much TESS light on the original Kepler pixel target as on the
faint source. Two more Gaia sources lie within four arcseconds of
the faint star, and one more that close to the bright star.
Even a good two-position fit cannot distinguish all of them.

We used 34 [instrument response files](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/)
across nine visits. A simulated drop in light at either position
separates algebraically from a change at the other. With equal white
pixel noise, allowing for the other star and small pointing shifts
increases the standard deviation for the faint source by a factor
of 1.25–1.73. Moving the injected image by 0.1 pixel in one of four
directions sends up to 15.3% of a faint loss to the bright estimate
and up to 1.1% the other way. These tests assume the instrument model.

In off-event images, the fitted bright flux was 1.02–1.12 times
its catalogue prediction. The brightest pixel in the median image
matched that of the predicted bright star in seven visits. It was one
column away in the other two. This is a registration check, not proof
of subpixel accuracy. No apertures, positions or timings were revised.

## What we can measure

We withheld the union of the [forecast intervals](Separation.md)
before estimating the noise. The 47,085 off-event samples yielded
1,995 sliding windows. Only 109 fit without overlap. Even these can
share instrumental noise. Each comparison counts windows in which
the fitted depth at the injected position exceeds that position's own
97.5th percentile from the same sector. The two injection columns
differ in timing. Both use the refitted Kepler filter.

| Injected loss | Unchanged controls | On time | At original search time |
|---|---:|---:|---:|
| Faint primary, 0.350 electrons/s | 25/952 | 27/952 | 25/952 |
| Same loss at bright position | 25/952 | 28/952 | 25/952 |
| Bright primary, 1,001 electrons/s | 25/952 | 952/952 | 235/952 |
| Faint secondary, 0.065 electrons/s | 29/1,043 | 29/1,043 | 29/1,043 |
| Same loss at bright position | 29/1,043 | 29/1,043 | 29/1,043 |
| Bright secondary, 184 electrons/s | 29/1,043 | 1,031/1,043 | 448/1,043 |

For the faint position, a primary has to compete with comparison
levels of 11.46–32.47 electrons/s and a secondary with 20.80–54.31.
The modelled signal hardly moves the controls. This data set can
test the much larger scenario of the **same fractional depth on the
bright star**, provided the timing is right. It cannot reliably test
the expected faint eclipse, or localize a loss that small. A diluted
binary could still produce a smaller signal at the bright position.

The [full counts](noise.json) and [visit ranges](noise-summary.json)
include cross-responses and cases where only the injected position
exceeds its level. The percentages describe this sample, with no
independent false-alarm or detection-probability interpretation.
The observed windows are still withheld at this checkpoint.

## Recount

Run `python -BI calibrate.py | cmp - noise-summary.json` here.
The private replay also checked 54 direct synthetic injections through
the pixel and time fits. The sums above pool the counts in
`noise.json` by the event type in `spatial-lock.json`. Source identities,
sky positions and exact forecasts remain private.
