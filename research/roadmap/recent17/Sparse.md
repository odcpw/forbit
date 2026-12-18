# Is there a repeat at the faint position?

**Four of five ZTF cycles dimmed at the main Kepler prediction.**
One Gaia measurement also dimmed in a sixth cycle. At the brighter
position, ASAS-SN sampled 11 cycles and the median change was close
to zero. The [local comparison](#did-nearby-stars-dim-too) also favours
the faint position. The physical cause and prior identification
remain open.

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

## Did nearby stars dim too?

**The main dip survived correction for changes shared by the field.**
We matched 26 comparison stars to exposures of the faint source.
Each of the 11 main exposures had 18–26 usable comparisons, or
9–14 when restricted to stars of similar brightness. All predicted
measurements were retained in both comparisons.

| ZTF timing | Original dip | Field median | Corrected | Corrected with similar stars |
|---|---:|---:|---:|---:|
| Main, refitted | 11.25% | 0.09% | 10.78% | 10.39% |
| Main, original search | 3.53% | 0.84% | 2.71% | 2.49% |
| Secondary, refitted | 2.18% | −0.06% | 1.50% | 0.92% |
| Secondary, original search | 0.72% | −0.04% | 1.05% | 0.87% |

We divided fluxes within each exposure before taking cycle medians.
Subtracting the published medians would give a different answer.
Dropping one comparison star at a time left the refitted main depth
between 10.71% and 10.79%. The corrected medians in g, r and i were
8.08%, 7.89% and 9.26%. None of the same 91 shifted control phases
was as deep with either comparison set. The secondary depends more
on which stars supply the calibration.

## Which position lost light?

The faint source has two Gaia neighbours only 2.96 and 3.46 arcseconds
away. We fitted all three together on [ZTF science cutouts](https://irsa.ipac.caltech.edu/ibe/cutouts.html).
Each of the 11 exposures had four comparison images of the same field,
filter and ZTF object, two before and two after. All 55 images and all
nine isolated reference stars per image were usable. The header seeing
ranged from 1.33 to 2.44 pixels.

| Cycle | Main exposures | Locally corrected catalogue dip | Faint position | Nearer neighbour | Farther neighbour |
|---|---:|---:|---:|---:|---:|
| 1 | 1 | 11.62% | 5.07% | −3.49% | 0.25% |
| 2 | 3 | 10.78% | 7.83% | 3.08% | −4.49% |
| 3 | 3 | −0.87% | 3.37% | −3.17% | 2.13% |
| 4 | 2 | 11.79% | 8.44% | 0.67% | 1.84% |
| 5 | 2 | 6.40% | 6.67% | −0.61% | 1.42% |

The catalogue percentage uses the catalogue object's own baseline.
The last three columns show fitted losses relative to the **combined
light of all three stars**. They use local comparison images and can
be negative. The faint position had the largest loss in 9 of 11
exposures and in all five cycle medians. Cycle 3 is a caution.
The catalogue and image measurements disagree even on the sign.

To check whether the method simply assigns every dip to the faint
position, we injected the same loss at each position in turn.
The table counts where the largest fitted loss landed.

| Injection site | Faint position | Nearer neighbour | Farther neighbour |
|---|---:|---:|---:|
| Faint position | 347 | 22 | 27 |
| Nearer neighbour | 2 | 357 | 37 |
| Farther neighbour | 0 | 18 | 378 |

These are 44 comparison images times nine fitted profiles per site.
The 1,188 fits reuse those images. The injection was 10% of combined
light, larger than the median 6.67% fitted loss at the faint position.
Six of 44 unmodified comparison images gave a faint-position loss at
least as large as the respective main exposure. Three of those six
came from the same exposure in cycle 3. These paired checks cannot
supply a probability of correct identification.

The brightest nearby star, 22 arcseconds away, was checked separately
with [TESS and Kepler](README.md). This closer comparison favours the
faint position among the three modelled stars. Imperfect profile
shapes, unmeasured proper motions of the neighbours and unresolved
sources remain possible. The catalogue measurements and the images
share photons. They count as one instrument.

The [VSX catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/B/vsx)
snapshot dated 18 October 2026 returned no entry within 60 arcseconds.
This does not establish novelty. We stop the case study here.

### Reproduction

The [field plan](Field.md) and [image plan](Images.md) preceded the
[image commitment](https://github.com/odcpw/forbit/commit/96fbcc3)
and [comparison membership](https://github.com/odcpw/forbit/commit/2c5a71c).
The [sealed results](https://github.com/odcpw/forbit/commit/454cc16)
cover [every image fit](images.json) and [both field comparisons](neighbours.json).
A second calculation subtracted the test losses directly from image
pixels and solved the fits by pivoted QR. It matched all 1,188
assignments. Direct exposure ratios reproduced the paired depths and
control ranks. Run these public checks here.

```sh
for set in images neighbours; do
    echo "$(jq -r --arg name "$set" '.[$name]' field-seal.json)  $set.json"
done | sha256sum --check
python -BI images.py | cmp - image-summary.json
```
