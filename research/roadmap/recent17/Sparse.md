# Is there a repeat at the faint position?

**Four of five ZTF cycles dimmed at the main Kepler prediction.**
One Gaia measurement also dimmed in a sixth cycle. At the brighter
position, ASAS-SN sampled 11 cycles and the median change was close
to zero. The faint position deserves a check for blends, bad exposures
and accidental timing matches. There is no confirmed object or secure
source identification.

This is one selected system. The three instruments supplied **8,366
usable measurements** after matching and quality cuts. The raw counts
greatly overstate how often we saw the relevant events.

| Position and survey | Usable | Main samples / cycles | Secondary samples / cycles | Off-event scatter |
|---|---:|---:|---:|---:|
| Faint, ZTF | 2,848 | 11 / 5 | 22 / 10 | 4.32% |
| Faint, Gaia G | 89 | 1 / 1 | 0 / 0 | 1.20% |
| Bright, ASAS-SN | 5,337 | 40 / 11 | 50 / 16 | 1.06% |
| Bright, Gaia G | 92 | 1 / 1 | 0 / 0 | 0.08% |

Only the bright position has a matching Sky Patrol entry. ZTF
returned no rows for the bright position. The bright Gaia visit falls
in one of the 11 cycles already covered by ASAS-SN. Each row counts
one light measurement per exposure or Gaia field transit. Sampling
a cycle more than once does not add independent eclipses.

## How much does the timing matter?

Positive numbers mean dimming relative to the off-event baseline.
Each exposure contributes to one cycle median, then each occupied
cycle receives equal weight. The two columns can use different
observations. These medians are descriptive across filters and
cover only the sampled parts of the dips.

| Comparison | Kepler refit | Original search |
|---|---:|---:|
| Faint ZTF primary | 11.25% over 5 cycles | 3.53% over 5 |
| Faint ZTF secondary | 2.18% over 10 | 0.72% over 7 |
| Bright ASAS-SN primary | 0.02% over 11 | −0.36% over 8 |
| Bright ASAS-SN secondary | −0.08% over 16 | −0.04% over 16 |

The five ZTF primary depths at the refit were 11.73%, 11.25%,
−0.52%, 11.87% and 6.40%. Gaia G changed by 9.83% at the faint
position and −0.08% at the bright one. A single Gaia observation
cannot establish a repeat. **No faint primary exposure was in the
window for all forecast alternatives.** Six ZTF secondary exposures
in four cycles survived that check.

For scale, if the 4.52% Kepler depth carried over in full, dividing
by the ZTF scatter and multiplying by the square root of 11 samples
gives 3.47. Counting only five cycles gives 2.34. The corresponding
secondary estimates are 0.90 and 0.61. These are optimistic planning
ratios. The observed depths differ from the assumed ones. Neither
ratio is a significance test. Crowding, colour, missing detections,
calibration and correlated measurements all matter.

## Evidence and sources

The [design](https://github.com/odcpw/forbit/commit/3a64368) preceded
archive retrieval. We [froze membership and all predictions](https://github.com/odcpw/forbit/commit/db474f3)
before scoring and [sealed both replays](https://github.com/odcpw/forbit/commit/4aedb92)
before comparison. The [coverage file](sparse-lock.json) gives samples,
cycles and cycles with multiple samples in that order. The [measurements](sparse-results.json)
include individual cycle depths in parts per million. Direct phase
remainders reproduced the memberships and all 80 cycle summaries
across both clocks. These 80 include overlapping measurements.
Verify the published commitment here with
`python -BI sparse.py seal sparse-results.json | cmp - sparse-seal.json`.
Raw files, exact times and source identifiers remain private.

* [Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)
  epoch photometry from ESA DataLink. Convert the offset G transit
  times from barycentric TCB to TDB. Match each propagated DR3 source
  independently to its DR4 position.
* [IRSA ZTF light curves](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html)
  with zero catalogue flags. Use Palomar UTC times converted to
  barycentric TDB and off-event medians per object identifier.
* [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html),
  release `85548276addd484b`, serve ID `59a069d24cd114b7`.
  Shappee et al., Sky Patrol V3 in preparation,
  [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)
  and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
  Use detected quality-zero rows and medians per field, camera and band.

## Can other phases look like this?

We set this [diagnostic](Shifts.md) **after** seeing the sparse
measurements. We [committed the exact phase sets](https://github.com/odcpw/forbit/commit/5262b97)
before scoring them. For each event, place disjoint windows around
the period. Compare only positions that have at least the same
number of sampled cycles and cycles with multiple measurements,
outside the forecast intervals. Use the same off-event reference.

| ZTF comparison | Measured dip | Other phases at least as deep |
|---|---:|---:|
| Main, refitted Kepler timing | 11.25% | 0 of 91 |
| Main, search timing | 3.53% | 3 of 141 |
| Secondary, refitted Kepler timing | 2.18% | 1 of 35 |
| Secondary, search timing | 0.72% | 28 of 94 |

The main dip is present in all three filters at the refitted timing.
Their cycle medians are 8.27% in g, 7.90% in r and 8.84% in i.
The filters sample three, four and three cycles respectively, with
overlap. The pooled median first combines filters within each cycle,
so it can fall outside the range of the three filter medians.
Dropping any one ZTF cycle gives 8.83–11.49%. Omitting each of the
17 Kepler events from the timing fit gives 9.76–11.25%.
At the original search timing the g estimate is 5.31% and r is
−0.39%, with no i observations. The clock matters.

The [image diagnostics](shifts.json) compare the 10th, 50th and 90th
percentiles inside the main window with those away from both events.
At the refitted timing the median positional offset is 0.101 versus
0.103 arcseconds, and the median margin above the detection limit is
2.13 versus 2.09 magnitudes. The median fit statistic chi is 0.956
versus 0.774, and sharpness is 0.041 versus 0.008. These checks cannot
remove blending or image-dependent errors.

Another calculation assigned the observations to phase bins first
and regrouped the cycles by time gaps. It reproduced all four counts.
The phase comparisons share calibration, observing seasons and a
selected object. **Zero of 91 is not a false-alarm probability.**

We queried Gaia DR4 eclipsing binary and two-body orbit tables for
the five DR4 identifiers returned around the two positions. Neither
query returned a row. SIMBAD queries failed with HTTP 503 and 404,
so this part of the catalogue check remains open.

The stronger independent evidence points to a recurring dip near
the faint position. The depth and unequal dips make an eclipsing
system worth testing. The source, physical cause, exact period
and prior identification are unresolved. No automated outreach
or promotion follows.
