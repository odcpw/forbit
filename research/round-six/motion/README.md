# Image size for moving objects

The previous [Pan-STARRS1 pilot](../../round-five/motion/README.md) had zero geometric support at the tested rates of 8, 16 and 32 arcseconds per hour within its central grid. On 15 December 2026, a fresh [IRSA ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html) science-image search returned an HTTP 200 response containing a database connection error. We therefore re-requested a wider footprint of the **same PS1 exposures** to measure how much of the limitation came from image size.

### Plan before downloading

Use the first-to-last exposure midpoint span, including the gap between nights. For a 25-hour interval at 32 arcseconds per hour, run

```sh
python -BI plan.py --hours 25 --rate 32
```

This calls for 3,392 pixels per side. A source could traverse 800 arcseconds during this interval. Add a 16-arcsecond radius for possible positions at the temporal midpoint and 8 arcseconds of padding on each side. Divide the resulting 848 arcseconds by the [PS1 scale of 0.25 arcseconds per pixel](https://ps1images.stsci.edu/ps1image.html). Round up to a multiple of 64 pixels, with a minimum width of 640 pixels. Budget four bytes per pixel and up to 64 KiB extra per file. The geometry assumes straight motion on a tangent plane at constant speed. These nominal sizes cannot ensure unmasked detector coverage.

A cap of 2,048 pixels gives a nominal maximum span of 58 hours at 8 arcseconds per hour, 29 hours at 16 and 14.5 hours at 32. Of the earlier 13 usable field pairs, 10, 4 and 0 respectively meet those span limits. Reject unsuitable spans or allocate a larger image **before** acquiring a pair. Restricting cadence can change the population under study.

### Matched comparison

We assigned rates in descending order to the four shortest of the 13 spans to bound transfer costs. Each original field contributes three [PS1 DR2 warps](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401032) on each of two nights. We retained the same image, filter, timing and sky position for each enlarged cutout, checked the entire original pixel array against its central crop, and required the sky projections at the center and corners to agree within 0.05 pixel.

| Time span in hours | Arcseconds per hour | Expanded side in pixels | Original directions /24 | Expanded directions /24 |
|---:|---:|---:|---:|---:|
| 24.715 | 32 | 3,392 | 0 | 5 |
| 25.743 | 16 | 1,856 | 0 | 23 |
| 27.514 | 8 | 1,088 | 0 | 16 |
| 27.792 | 8 | 1,088 | 0 | 11 |

The comparison uses the same 797 midpoint sites on a 1-arcsecond grid inside a 16-arcsecond radius for both footprints. Each site is translated along 24 directions at 15° intervals, then transformed from the ICRS tangent plane through each frame's native FK5 WCS at the actual exposure midpoint. A direction qualifies if at least one site leaves the nearest pixel center at least 18 pixels from an invalid pixel or padded image edge in **all six frames**. This differs from the earlier 129 × 129 starting-position grid. Counts in [summary.json](summary.json) represent overlapping paths. They do not estimate recovery probability or statistical power.

All 24 expanded images together used 415,972,800 bytes. A separate check using spherical directional offsets and explicit circular pixel neighborhoods reproduced all eight path and direction counts.

These four fields and eight dates are now development material. Exclude them from future blind tests of this approach. The other nine original blocks were checked for geometry and timing only. No source search, brightness fit, injection or orbit recovery occurred. This pilot provides zero fresh validation blocks for either PS1 or ZTF. Source trailing, parallax, acceleration, systematic artifacts and false alerts still need evaluation.

### Private replay

Use the [round-five environment and image reserve](../../round-five/motion/README.md). Set `BASE` to the original private motion directory and `WIDE` to a separate private directory. To retrieve the pilot once, pass `--fetch` with both directories. Its requested files are capped in total at 495 MiB. The default is offline.

```sh
python -BI plan.py --base "$BASE" --root "$WIDE" > "$WIDE/check.json"
cmp "$WIDE/check.json" summary.json
```

Exact replay needs the original 24 expanded FITS files, private manifest and previous motion reserve. A different sky sample can yield different sizes and coverage. Keep all rosters and private observations outside Git.
