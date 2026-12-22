# KIC 4862377 and its eastern neighbour

**Treat the 2.76-day signal as an off-target blend.** The Kepler pixels point to
Gaia DR3 **2073477272689399552**, 7.47 arcseconds from KIC 4862377. Resolved
Palomar observations support the same interpretation. A weaker dip halfway
between the main events suggests an eclipsing binary. The exact stellar
configuration and any prior identification remain open.

![Kepler source location and Palomar differential photometry](evidence.svg)

The right panel shows the night with most coverage. Positive magnitude
differences mean the eastern source got fainter relative to KIC 4862377.
Points average at least two matched exposures per ten minutes. Bars propagate
the reported magnitude errors, ignoring shared systematics. The horizontal
axis uses a prediction fitted to Kepler alone.

## Why the original screen was misleading

The [KBonus-BKG](https://doi.org/10.17909/7jbr-w430) curve belongs to
a faint star at the edge of **another star’s stamp**, KIC 4862360.
On 58,534 quality-zero samples in quarters 2–17, the unflattened
`FLUX / SAP_FLUX` ratio was 0.9524187986083253 with scatter below
3 × 10⁻¹⁶. The screen also used a detrended column. Agreement with
the original aperture supplies little independent evidence here.

The initial checks had just four centroid measurements, with a median
5.86 arcsecond offset. The recorded TESS check in [inputs.json](inputs.json)
covered eight sectors and yielded an aperture contrast of 0.76 across
56 events. It failed to establish a source. These are archival diagnostics.
The original screen and its validation decisions remain unchanged.

## Kepler localization

We used every [long-cadence pixel file for KIC 4862360](https://archive.stsci.edu/missions/kepler/target_pixel_files/0048/004862360/),
including quarter 1 where the target had no usable KBonus PSF series.
At the original search period of 2.7632985802 days and epoch 169.83293933
BKJD, fit a 1.56-hour box integrated over each exposure, with a separate
linear baseline per event and pixel. Retain events with at least two
cadences on either side and in the dip. Clip extreme losses at five robust
scales per pixel. Across 17 quarters this gave 462 usable events.

Model the missing light with the [Kepler detector response](https://archive.stsci.edu/missions/kepler/fpc/prf/)
from the four actual channels. Interpolate the five calibration images by
inverse distance and sample the combined image at subpixel offsets. See the
[Kepler Archive Manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf#page=43).
Project Gaia DR3 positions to each quarter with linear proper motion where
available. Refine pointing on the bright stamp star in the median image.

After whitening each quarter by the larger of its empirical pixel scatter
and propagated noise floor, subtract a fitted sky. For whitened, projected
difference images d and candidate profiles p, compare the signed contrast
Σ(pᵀd) / √Σ(pᵀp). Scan ±10 arcseconds on each axis without imposing a
catalogue position. The best fit is 7.46″ east and 1.21″ north of KIC
4862377, **0.10″ from the eastern source**. Repeating the fit on the
original quarters 2–5 and separately on the other 13 puts both peaks
within 0.16″ of that source.

Fit multiple sources together by solving the stacked weighted least-squares
problem, allowing signed amplitudes. The original target's nominal contrast
falls from 7.67 in isolation to 0.70 with both neighbours included.

| Gaia DR3 source | Primary loss, e⁻/s | Half-cycle loss, e⁻/s |
|---|---:|---:|
| KIC 4862377 · 2073477272689398144 | 0.09 ± 0.12 | −0.21 ± 0.12 |
| Eastern source · 2073477272689399552 | 54.94 ± 1.17 | 7.48 ± 1.15 |
| KIC 4862360 · 2073477277001654912 | 0.15 ± 0.18 | −0.09 ± 0.19 |

Adding the next star, Gaia DR3 2073477276995419008, leaves 54.86 ± 2.76
on the eastern source. The quoted errors use a diagonal working covariance.
Only 7–10% of the eastern star’s modeled response falls on usable pixels.
Single-channel fits scatter by several arcseconds. Omitting one channel
at a time places the peak 6.90–7.75″ from the original target. The small
combined offset is a measured distance, with no claim of 0.10″ astrometric
precision. Absolute fluxes and fractional eclipse depths are especially
sensitive to the response wings.

## Which clock fits?

Extract the three sources and a sky simultaneously per exposure, remove a
41-sample median trend within each quarter and fit a robust Gaussian dip
to refine the eastern source’s epoch and period. The resulting clock is
**2.7633114838 days**, centred on 874.47265767 BKJD (BJD TDB − 2454833).
The formal period error is 0.47 seconds. The first 11 quarters and final
six yield 2.7633124 and 2.7633027 days respectively.

At the original clock, alternating primary events give 55.38 ± 1.85 and
53.90 ± 1.70 e⁻/s. There is little evidence for doubling the period.
The much shallower half-cycle signal disfavors a train of identical dips
at half the period. Both early and late images favour the east for that
weaker signal. This makes a primary and secondary eclipse plausible.
[Full Kepler measurements](results.json) include the alternative fits.

## Independent telescope

We checked the [ZTF public archive](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html)
using four r-band object IDs from two fields. The [comparison](ztf-clock.json)
was fixed before joining magnitudes to predicted phases. The object
summaries and observing metadata had already been examined. This is a
retrospective check of one selected system, with no blind survey claim.

Convert the [mid-exposure MJD](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf)
from UTC to BJD TDB at Palomar. Keep zero catalogue flags, remove the
median magnitude per object ID and difference the two stars in each shared
exposure. Use the same Kepler clock with no phase adjustment. Of 334 pairs,
74 fall within the predicted dip, 40 in the comparison windows 0.10–0.40
days before or after. The mean east-minus-target change is **+0.075 mag**.
Giving equal weight to UTC dates yields +0.070 mag. The result is
dominated by one night, 15 November 2018, with 70 of 74 in-dip pairs.
Excluding that date yields +0.086 mag from just four remaining in-dip
pairs. The timing extrapolation, sparse coverage and possible photometric
systematics limit the interpretation. [Nightly results](ground.json)

## Replay

From the repository root with the scientific Python environment, allow
about 80 MiB in a private temporary directory. Replays require the
exact input hashes. A future ZTF release can change the API response.
The saved catalogue subset and survey summaries retain the original
digests. The private survey packets are unnecessary for the two fits.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
q=research/kic22
work=$(mktemp -d)
python -BI "$q/localize.py" "$work" --download | diff - "$q/results.json"
python -BI "$q/ground.py" "$work" --download | diff - "$q/ground.json"
python -BI "$q/plot.py" | diff - "$q/evidence.svg"
```

The catalogue snapshot used [ESA Gaia DR3](https://gea.esac.esa.int/archive/).
The following ADQL query selects the field.

```sql
SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,phot_variable_flag
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
CIRCLE('ICRS',298.16977643,39.92423369,0.008333333)) ORDER BY phot_g_mean_mag
```
