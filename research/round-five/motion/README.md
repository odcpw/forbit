# Two-night image reserve

This collects [Pan-STARRS1 single-epoch warp cutouts](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401032) from MAST as a **separate instrument study**. The IRSA ZTF image service returned an archive database error during acquisition. No Pan-STARRS pair counts toward the [ZTF trial](../../round-four/motion/plan.json). All controls, calibration splits, thresholds and scoring remain unassigned. No moving sources are sought by these scripts.

## Independence and admission

- [history.py](history.py) collects the pointings and UTC dates of complete and partial ZTF runs from a read-only station snapshot. It reads acquisition metadata only. Earlier orbital study pointings and a separate format probe are excluded too. A private random seed selects 64 pointings uniformly in solid angle over declinations −20° to +65°, requiring over 11° from historical positions and over 6° from one another. This separation favours regions away from the prior survey. It cannot demonstrate statistical independence of detector or sky residuals.
- [collect.py](collect.py) freezes up to 32 two-night requests before downloading those images. Each field gets the closest eligible pair of unused nights (1–7 days apart), with earlier dates breaking ties. A failed field still reserves both dates. The pointing must offer at least three good-flag warp rows per night, spaced by ≥8 minutes and spanning 0.51–5 hours in the listing. We request up to four 640 × 640 pixel cutouts each night and stop at 16 geometrically eligible blocks or exhaustion. A complete first attempt is bounded by 64 listings and 256 cutouts, with at most two requests per product, using at most three concurrent downloads.
- Check each FITS header, instrument, band, time, pointing, pixel scale, projection and validity mask. Use [TAI start times](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391) plus half the header exposure duration, converted to UTC. Require a mid-exposure UTC date matching the listing, start times within five seconds of the nominal listing epoch and ≥40% finite pixels per frame. Retain the first chronological pair of triples sharing at least 500 aperture sites across all six views. Each triple spans ≥30 minutes with ≥8 minutes between visits. We check a central 129 × 129 grid at 1 arcsecond spacing. Each usable site's nearest detector pixel must be at least 18 pixels from an invalid pixel or padded image edge in every frame. Sites can overlap. They are a geometry diagnostic and never count as independent examples.
- [support.py](support.py) counts blocks allowing at least one six-frame straight-line path at each rate. It checks 24 position angles in 15° steps using the actual time intervals and nearest grid location. A valid stationary footprint does not guarantee support for a fast source. This diagnostic uses only timestamps and finite masks. It does not model accelerations, parallax, sensitivity, image artifacts or survey completeness. No signal is injected or fitted.

A block passing the geometry checks still needs an independent calibration set, a prespecified Pan-STARRS trial design, instrument-specific reductions, an updated exclusion check and the [power gate](../../round-four/Power.md). The previous experiment used larger ZTF fields and different sampling. Its sensitivity numbers cannot be carried over.

## Run on a private cache

Use the same Python, NumPy, SciPy and Astropy environment as [round four](../../round-four/README.md). Set `PRIVATE` to a fresh directory outside the checkout with restricted permissions. Preserve the seed, history, selection, image files and inventory privately. The example assumes an existing fOrbit station with complete and partial records. Never replace an existing history file. A different station creates a separate study.

```sh
umask 077
mkdir -p "$PRIVATE"
test ! -e "$PRIVATE/history.json" && ssh -o BatchMode=yes -o StrictHostKeyChecking=yes "$HOST" \
  'cd ~/.local/share/forbit/station && python -BI -' < history.py > "$PRIVATE/history.json"
python -BI collect.py --root "$PRIVATE"
python -BI collect.py --root "$PRIVATE" --offline
python -BI support.py --root "$PRIVATE"
```

Resume with the same root and one process at a time. Completed blocks are checkpointed atomically to `inventory.json`. The offline check verifies the snapshotted prefix, including product hashes, selected epochs and support masks. Loss of cached evidence is a hard error because a newly generated remote cutout can differ bytewise. Each block that lacks sufficient support stays in the inventory. Only aggregate counts should be shared.
