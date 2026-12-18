# Row 1 · Determine which light falls

This is a diagnostic after the [16-alert review](README.md). The
early secondary search identified a dip near two thirds of a cycle.
The combined test at a third of the period was weak. Both results
were known before defining this diagnostic. Use no new detection
threshold and do not use this row to calibrate a method.

* Split the shorter clock into its two intervening phases. Measure
  depths in the original [paired apertures](../../../station/vetting.py)
  at phases 0, 1/3 and 2/3, using the original width and period.
  Keep the early and late samples separate. Report the archived
  early-selected secondary fit alongside these fixed-phase checks.
* The KBONUS-BKG header assigns a different original pixel target
  from the faint source. The archive returned no direct standard
  light curve or pixel directory for this source. Both directories
  for the original target listed 18 quarters. The [directory hashes](products.json)
  cover metadata only. Use all listed files where available.
* Verify byte integrity, target identity, time origin, common
  cadences and quarter before measuring. Apply the previous standard
  aperture and pixel comparison at the 17 assigned events. These
  apertures belong to the **original target**. A null result there
  cannot rule out a nearby faint variable.
* Use the sky transform in each pixel file to check which source
  is on the recorded pixels. Evaluate the primary and early-fitted
  secondary separately with the station's existing difference-image
  method. Keep cuts at the detector boundary and missing events
  visible. Report offsets as diagnostic distances only. Inspect
  available archive windows for a different instrument before using
  new flux from it.

This comparison reuses the same Kepler photons throughout. None of
its diagnostics identify an object conclusively or constitute an
independent detection.
