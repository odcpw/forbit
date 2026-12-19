# Two clocks on one patch of sky

HAT-P-37 has a known transiting planet. Our [earlier test](../forward/)
gave this aperture every miss outside 15 minutes. We suspect a separate
binary dominates the rapid oscillation. Here we ask where the two
signals land on the detector.

## Freeze before acquiring the two test visits

Use TESS two-minute target pixels from sectors 26 and 40 for development.
Sector 82 was previously studied and is excluded. Use **74 and 80** as
unopened checks of the same field, without substitution. Sector 74 starts
the final group of visits in the target lists through 96 and 80 is the
last visit before 82. Identify files by their public manifest names.
[The roster](field.json) and both metrics are fixed before obtaining
these test pixels. The visits are archival. The star and the possible
contamination were already known.

Use the 2012 period and duration in the [old roster](../forward/roster.json).
Fit only early spatially separated event centres with the
[previous regression](../forward/Transits.md). Freeze the epoch, period
and covariance before opening the two new visits. In each test visit
require both difference images to land within 0.5 pixel of their
hypothesized source and have it as the nearest Gaia object. Also require
at least three accepted events with median absolute error at most ten
minutes separately in the spatial estimate, the nearest target pixel and
the other pipeline aperture pixels. The last two use disjoint pixels but
share timestamps, stars, pointing and systematic errors. Require every
check in both visits. Retain failures. This is a case study with no
automatic promotion.

## Independent geometry

We queried the [Gaia DR3 archive](https://gea.esac.esa.int/archive/)
for G < 18 within 0.05 degree of (284.2960393, 51.2691212) in ICRS.
Use linear proper motion from epoch 2016, including the cosine correction
in right ascension. Fall back to a static coordinate when proper motion
is missing. Project with the aperture WCS and add the median POS_CORR
shift. The eclipsing binary is DR3 2133946877454121984 and the planet
host is 2133946843094378752. Only the binary frequency is imported.
Convert [Gaia frequency in inverse TCB days](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_eclipsing_binary.html)
to inverse TDB days. No Gaia eclipse phase is propagated.

The public inputs can be reselected with these queries. The snapshot
contains the columns used and digests of the original responses.

```sql
SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,phot_variable_flag
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
CIRCLE('ICRS',284.2960393,51.2691212,0.05)) AND phot_g_mean_mag<18
ORDER BY phot_g_mean_mag

SELECT * FROM gaiadr3.vari_eclipsing_binary WHERE source_id=2133946877454121984
```

## Difference images

For each [MAST target pixel file](https://archive.stsci.edu/missions-and-data/tess/data-products)
require the expected TIC, sector, cadence and time system. Check each FITS
checksum except the empty cosmic-ray extension without a checksum. Use
zero-flag samples with finite times, pointing and all pixels, and strictly
positive errors. Keep the original cadence.

Let Y have a column per pixel. Remove each mean. Project out a line in
time and both pointing offsets through quadratic order with an orthonormal
basis Q, using M = I − QQᵀ. Regress MY on the columns of M times a sine
and cosine at twice the Gaia frequency. This gives two coefficient maps.
Take their leading common phase by singular value decomposition after
dividing columns by their median pixel errors. Choose the sign that
makes the largest absolute excursion positive. This map localizes the
oscillation without a prior on its position. See also the amplitude
mapping of [Higgins and Bell](https://doi.org/10.3847/1538-3881/acb20c).

Next augment Q with sine and cosine pairs at the first six harmonics
of the binary frequency. At the early prediction evaluate a unit-depth
trapezoid h with 20% ingress averaged over each two-minute exposure.
The image of **missing** flux is

    D = −hᵀ M Y / (hᵀ M h).

Projecting the template too matters if the two clocks are correlated.
Fit each difference map with a positive integrated Gaussian plus
constant, allowing the centre and both widths to float. Start at the
strongest standardized pixel, then compare the fitted centre with all
catalogue positions. Distances are descriptive. The detector response,
proper motion assumptions and spatially correlated noise limit precision.

For timing, compare the SPOC aperture with pointing removal, that
aperture with binary harmonics removed, the disjoint subsets and
the joint spatial weights of [detector.py](detector.py). Include all
catalogue sources with G < 15.5 within 3.2 pixels, plus a flat sky.
The centroid fits use the original images independently of these weights.
The test centre finder searches each corrected time series anew at the
historical period, without access to the predicted epoch. The prediction
enters only the error calculation and the separate missing-flux map.
