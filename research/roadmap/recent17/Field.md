# Do other stars dim on the same exposures?

This last check for [the sparse system](Sparse.md) reuses the
published ZTF exposures. We already know the measured recurrence.
A shared zero-point error or a blend could mimic it. Neither this
test nor another extraction of the same images is a new blind trial.

## Local comparison stars

Use Gaia DR3 sources 10–55 arcseconds from the faint position with
both proper motions. Request the public ZTF light curves for a
60-arcsecond cone. If necessary, use separate small cones covering
those same positions. Use only the target's existing exposures,
requiring the same exposure ID, filter, field, CCD, quadrant and
observation time. Use unflagged detections within one arcsecond of
the propagated Gaia position. Require a unique sky association.
Count a star at most once per exposure, retaining its nearest
measurement if necessary. Do not select on variability.

Scale every ZTF object identifier by its own median flux outside
the existing masks of both events and all forecasts. Require at
least ten reference measurements per identifier. Include all valid
comparison stars. Also report the subset with off-event median
magnitude within 1.5 magnitudes of the target in that filter.
Freeze matches and comparison membership before measuring the dips.

Divide target relative flux by the median relative comparison flux
on the same exposure. Require three comparison stars. Report both
the original and corrected signal on the same supported subset.
Keep missing visits visible. Use one median per cycle followed by
the median across cycles. Check both forecasts and both types of
eclipse. For the refitted main event also show each filter, omit
each comparison star in turn and repeat the existing phase check
without selecting new comparison phases. Recheck support after any
missing coverage. No significance or discovery probability follows.

## Can the pixels separate the close neighbours?

For every main exposure at the Kepler refit, request the public ZTF
science cutout plus the nearest two earlier and two later off-event
exposures at that same object identifier. Include the cycle that
did not dim. Use no flux-based replacement. Check availability,
registration and seeing before trying to interpret a difference
image. Stop if the data cannot separate sources roughly three
arcseconds apart. Freeze the pixel calculation and image hashes
before reading pixel values. Report losses and keep source claims
conditional on model checks.

Check the VSX catalogue near the field. Catalogue coverage remains
incomplete. No period changes, promotion or specialist contact.
