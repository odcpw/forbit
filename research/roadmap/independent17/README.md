# Did the dips repeat in another telescope?

**No convincing repeat in these observations. All three remain unresolved.**
The [earlier check](../extended/) compared reductions of Kepler exposures.
Here we used independent photometry from TESS, ASAS-SN, ZTF and Gaia.
Row 7 has useful TESS coverage but uncertain timing. Row 13 would usually
escape detection even on time. For row 16 the only TESS opportunity falls
partly outside good coverage. The giant host makes a short, deep transit
hard to explain.

This is a retrospective investigation. We changed the sky estimator after a
crowded field gave a negative baseline. No new filter, promotion or outreach
follows from these stars. The TESS cutouts were already on the station.
Re-extracting them adds no new exposures to that archive.

## Timing and sensitivity

We recovered 157,738 quality-zero cadences in all 26 archived
[TESSCut](https://mast.stsci.edu/tesscut/) sectors across the three targets.
Four of five potential windows support a local depth measurement. Positive
numbers mean dimming. Each comparison level is the 97.5th percentile of
same-sector control depths in parts per million of the predicted target flux.

| Anonymous row | Kepler depth | TESS core points / expected | TESS depth | Comparison level | Recovery on time |
|---|---:|---:|---:|---:|---:|
| 7 | 6,563 | 82 / 86 | 2,059 | 3,980 | 68–78% |
| 7 | 6,563 | 260 / 259 | 1,680 | 4,222 | 68–85% |
| 13 | 669 | 21 / 21 | 1,488 | 2,019 | 8–9% |
| 13 | 669 | 189 / 189 | 45 | 2,975 | 7–8% |
| 16 | 691 | 35 / 124 | unavailable | 2,385 | unavailable at event |

We reproduced the station's [Kepler timing fit](../../../station/science.py)
on the exact [KBONUS-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg) inputs.
Period and pivot epoch come from a robust softened-box fit at fixed
search width. For cycle j the formal variance is
`C(epoch,epoch) + 2j C(epoch,period) + j² C(period,period)`.
This local error estimate can miss unstable fits.

[Measurements](measurements.json) list depths in the order of the fitted
prediction, original search prediction, refits omitting each Kepler dip
in turn (mask ±2 widths), then −2 and +2 formal standard deviations.
Every supported alternative also falls below its comparison level.
We never fit timing to the follow-up photometry.

Row 7 illustrates the risk. Removing one dip moves a prediction by up to
20.7 hours, beyond the 14.4-hour search width. The original search times
are 20.1 and 25.4 hours later than the fit. Injecting a unit dip at those
times and measuring at the fitted times gives responses of −0.35 and −0.17.
The dimming can land on a shoulder and look like brightening. The
`clock_response` arrays give this transfer for every tested timing.

### How the TESS check works

* Use mid-exposure barycentric TDB times and catalogue proper motion at
  each sector. Sum pixels within 1.5 pixels and subtract the area-scaled
  fainter half beyond three pixels, selected by sector median.
  Scale by [TIC v8.2](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=IV/39/tic82)
  T magnitude with [zero point 20.44](https://tess.mit.edu/public/tesstransients/pages/readme.html).
* Within ±1.6 search widths, remove a local line from the dip template.
  For residual projection M, nine-point exposure-averaged template b and
  negative differential counts y in target ppm, depth is
  `(Mb)ᵀy / ‖Mb‖²`. Require 70% core coverage and 0.6 widths of samples
  on each shoulder beyond 0.75 widths. Counts can exceed the rounded
  nominal cadence expectation at a boundary.
* Try 300 evenly spaced control centers per sector, excluding gaps and
  placements within 2.5 widths of the tested times. For a dip with the
  same shape and depth as Kepler, a fixed linear extraction shifts each
  control depth by exactly the injected depth times the aperture gain.
  Calculate gain with pixel-integrated Gaussian profiles of dispersion
  0.6 and 0.9 pixel, including sky subtraction. Report fractions above
  the original comparison level for smaller gain, larger gain and unit
  gain. The table shows the first two. These are sensitivity scenarios.
  Controls overlap, the actual PSF and color dependence are uncertain,
  and no false-alarm or exclusion probability follows.

The modeled target contributes only 10–17% of raw aperture counts
(including sky) in row 13. Rows 13 and 16 each have a neighbor within
21 arcseconds no more than one G magnitude fainter. We cannot localize a
dip to the target with these observations.

### Sparse photometry

| Row | ASAS-SN inside / total | ZTF inside / total | Gaia G inside / total | Expected signal / noise |
|---|---:|---:|---:|---:|
| 7 | 6 / 2,817 | 0 / 775 | 0 / 86 | 0.54 |
| 13 | 23 / 5,914 | 1 / 1,799 | 0 / 94 | 0.09 |
| 16 | 8 / 3,083 | 2 / 3,034 | 0 / 84 | 0.12 |

Only 40 of 17,686 samples fall within a half-width of a fitted center.
Just one stays inside under the original and all omission fits. No
Gaia sample falls inside under any of these timings. The last column
assumes independent noise, full Kepler depth δ in every included point,
and equal contrast across bands. It is `δ √Σ(nᵢ / σᵢ²)` with in-window
counts and per-survey scatter from 1.4826 times the median absolute
deviation. Clustering, stellar variability, dilution and nondetection
cuts limit this estimate.

Use [Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html)
quality-zero positive ASAS-SN detections normalized by camera, field
and band, plus quality-zero Gaia G transits. Both have barycentric TDB
timestamps. Keep [ZTF](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf#page=96)
unflagged measurements within one arcsecond, normalized by object ID,
and convert UTC MJD to barycentric TDB for Palomar. Check exposure IDs
for duplicates. Different filters and instruments cannot by themselves
identify which blended source dimmed.

## Could a short transit on the giant be that deep?

Stellar radii in solar units from [Kepler DR25](https://exoplanetarchive.ipac.caltech.edu/docs/API_keplerstellar_columns.html)
(`q1_q17_dr25_stellar`) and [ESA Gaia](https://gea.esac.esa.int/archive/)
(`radius_gspphot` in DR3 `astrophysical_parameters` and DR4 `ap_xp`)
are 1.00 / 1.76 / 1.43 for row 7, 1.01 / 1.93 / 1.93 for row 13 and
15.89 / 13.11 / 11.58 for row 16. The DR3 position propagated to the
[KBONUS coordinate epoch](../../../station/shortlist.py) and the DR4
counterpart each agree within 0.1 arcsecond, and G agrees within 0.1 mag.
Row 7 changed Gaia ID and its DR3 RUWE is 9.94, so astrometry needs
care. No DR4 two-body orbit or eclipsing-binary table entry matched
these exact IDs. Missing entries establish neither singleness nor novelty.

Take the smallest listed radius and largest central mass among DR25,
DR3 FLAME and DR4 GSP-Phot and FLAME to favor a short transit. This
combination is a sensitivity check and has no confidence level. For
row 16 that gives 11.5836 solar radii and 3.185 solar masses. Even
allowing the surface brightness to reach twice the disk average,
the fitted depth would require at least 2.10 Jupiter radii. A grazing
transit trades depth for duration. We can bound that trade for *any*
opaque companion radius on a circular orbit with negligible companion mass.

Let k be the radius ratio, b the minimum projected separation in stellar
radii and T the first-to-last contact duration. From the
[circular transit geometry](https://arxiv.org/abs/1001.2010), define
`L = (a/R★) sin(πT/P)`. At contact
`(1+k)² = b² + [(a/R★)² − b²] sin²(πT/P)`.
For L below one, penetration `h = 1+k−b` therefore satisfies

```text
h ≤ L² / (1+k + √((1+k)² − L²)) ≤ U / (1+k)
U = 1 − √(1 − L²)
```

At transverse offset x the overlap length is at most the positive part
of `h − (1+1/k)x²/2`, using `√(r²−x²) ≤ r−x²/(2r)` on both circles.
Integrating that parabola bounds the overlap area by
`(4√2/3) √k U^(3/2) / (1+k)²`. Maximizing in k gives k = 1/3.
The brightness assumption then bounds fractional loss by
`√6 U^(3/2) / (2π)`. We report no ceiling for L ≥ 1.

If row 16 had 6.9 hours between contacts, the ceiling would be 120 ppm.
At the full template support of 8.28 hours it is 208 ppm. Reaching
691 ppm requires at least 12.34 hours. At 13.8 hours the ceiling rises
to 971 ppm. **The search width does not measure contact duration.**
Longer contacts, eccentric motion, stellar parameter errors and a
different source remain possible. Resolving the host and measuring
ingress and egress would be more informative than more sparse visits.

A [second bound](Contrast.md) uses the observed rate of dimming without
assuming a duration. A circular transit by a body of radius three Jupiter
radii could account for at most 273 ppm of the observed 618 ppm mean
contrast under the four-hour timing scenario. The individual events
range from −235 to +1,649 ppm. This is an exploratory model check.

## Replay and data credits

Run `python -BI audit.py` here with NumPy, SciPy and Astropy to recount
the public summary and check the duration ceiling from the reported
dimensionless span. Full photometric replay needs the private snapshot.
Run `OPENBLAS_NUM_THREADS=1 python -BI audit.py "$snapshot" | cmp - measurements.json`.
The snapshot contains the prior alert sample and three FITS files under
`kepler/`, three content-addressed station reports in `station/watch/`,
compressed cutouts in `packed-tess/` and catalogue and time-series
responses with adjacent `.meta` receipts. Separate SHA-256 commitments
cover the 57 files and their 24 query receipts. Source IDs, coordinates,
epochs and raw photometry stay with the operator.

The 17 December 2026 retrieval used ASAS-SN Sky Patrol V3 (Shappee
et al., in preparation, release `85548276addd484b`, serve ID
`59a069d24cd114b7`), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)
and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
Gaia data are from ESA/Gaia/DPAC, [Prusti et al. 2016](https://doi.org/10.1051/0004-6361/201629272)
and Gaia Collaboration, *Gaia Data Release 4, Content and properties*,
as credited in the responses. We acknowledge NASA, MAST, IRSA, ZTF
and CDS VizieR for the mission and catalogue products used here.
