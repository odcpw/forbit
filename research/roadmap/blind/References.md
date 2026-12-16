# 05/17 · Choosing an orbit before looking at the light curve

An orbit can predict little variation in brightness. Start with spectroscopy,
then ask how often TESS identifies that orbit, including the cases that give
no usable prediction. The reference here is an external period estimate.
A disagreement alone cannot tell us which instrument, fit or association failed.

## Reference selection

[Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) observed before TESS.
Use the single-lined and double-lined spectroscopic solutions, SB1 and SB2,
in [nss_two_body_orbit](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_non--single_stars_tables/ssec_dm_nss_two_body_orbit.html).
Both require a fitted period. Reject joint fits, circular fallback fits and
any source with more than one row in the orbit table. Require the full
spectroscopic parameter mask, no photometric observation counts and no
processing flags except SB2's skipped trend analysis (bit 23). This excludes
the warnings for weak period evidence, unusual eccentricity, photometric
period agreement and uncorrelated velocities.

The [SB1 processing study](https://arxiv.org/abs/2410.14372) recommends
at least 20 good velocities, semi-amplitude significance at least 40,
efficiency at least 0.2 and RUWE below 1.4 for its stricter sample.
Apply these limits to both classes, requiring 20 velocities per component
for SB2. Extending the limits to SB2 is our choice. Also require absolute
goodness of fit at most 3, spectroscopic period confidence at least 0.999
against white noise and positive relative period error at most 0.0001.
A small formal error does not resolve aliases. Require proper motion and
exclude duplicated Gaia entries and any multi-peak or odd-window detections.

Two groups stay separate from the primary comparison. The SB1 study cautions
about periods below two days. Its sections 4.2 and 6.3.2 also describe how a Gaia
photometric period could enter the search. Set aside every published Gaia
CU7 eclipsing-binary match even when its RV flag is clear. An absent CU7
entry cannot exclude all upstream selection by brightness variability.

[SB9 at HEASARC](https://heasarc.gsfc.nasa.gov/W3Browse/all/sborbitcat.html)
provides a second check using explicit Gaia DR3 identifiers. Remove ambiguous
links and systems where any linked period disagrees by over 0.1%. Count a
corroboration only for a pre-2014 orbit with at least ten primary velocities,
a positive period error within 0.1% of the Gaia period, an ordinary periastron
epoch, no assumed period or epoch and no note suggesting a fixed, adopted
or photometric solution. These metadata screens cannot certify every original
fit. All labels come from Gaia. Missing SB9 coverage is allowed.

## Selection counts before matching to TESS

| Step | Remaining systems |
|---|---:|
| Gaia SB1 or SB2, 0.4–10 days | 40,911 |
| Exactly one orbit record | 39,460 |
| Velocity fit and quality cuts | 2,868 |
| Astrometry and image quality | 1,882 |
| Historical consistency | 1,881 |
| Primary, at least two days and outside CU7 | 1,647 |

Of the 1,881 systems, 136 have CU7 entries and 137 are below two days.
The groups overlap on 39 stars. Six systems have linked SB9 records and
only two pass the extra corroboration screen. This is predominantly a
single-catalogue benchmark. The cuts favour well-measured, bright systems
and remove many eclipsing binaries from the primary comparison. The results
cannot estimate completeness or the false-alarm rate of a planet survey.

## Reproduce the pool

Use Python 3.11+ in this directory with a private cache outside Git.

```sh
work=$(mktemp -d)
python -BI references.py "$work" --fetch
python -BI references.py "$work"
```

The [selector](references.py) checks the full Gaia orbit file, the SB9
snapshot and two all-sky Gaia TAP extracts. It hashes sorted lines for TAP
to allow reordering. A changed upstream snapshot stops the replay.

Each run directory gets one random salt. Keyed hashes of Gaia identifiers
let the TESS matcher see only an opaque key, J2016 ICRS position, proper
motion in mas/yr (including the cosine factor on RA) and G magnitude.
Keep `labels.json`, the salt and source files away from prediction.
The coordinates remain publicly identifiable. This is procedural blinding,
with no guarantee against deliberate catalogue lookup.

The reference selection was developed using catalogue metadata and
aggregate quality checks before any TESS scoring. A preliminary pool
excluded all CU7 matches. The final roster retained those matches for the
separate sensitivity comparison before the photometric selection was sealed.
The original private salt is needed for byte-identical keys. A new salt gives
the same reference pool and different keys.
