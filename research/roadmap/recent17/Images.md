# Can we tell which of the three close stars lost light?

The [image roster](Field.md) has 11 main exposures, each with two
preceding and two following comparison exposures of the same ZTF
object. All 55 are distinct. The source catalogue gives three
positions within four arcseconds, including the faint object.
Use them in increasing order of separation from the faint object.
The two nearby entries lack measured proper motions. Hold them
fixed at their DR3 coordinates and propagate the others.

We have seen the catalogue depths and some image headers. This
calculation uses the **same exposures** as the sparse result.
The goal is to find out whether image quality can distinguish
the positions. No new period estimate or survey change follows.

1. For each science cutout, check detector, filter, pointing,
   exposure ID, time, seeing and the presence of all three sources.
   Select comparison stars solely from Gaia DR3, between 10 and
   50 arcseconds away, with proper motions, G between 13 and 18.5
   and no other DR3 entry within eight arcseconds.
2. On an 11 × 11 pixel patch around each comparison star fit a
   circular Moffat profile with shape parameter 3.5 integrated
   on a 3 × 3 subpixel grid plus a tilted sky plane. Fit a shift
   of up to one pixel per axis and full width at half maximum
   between 1 and 6 pixels, starting at the header seeing.
   Keep only finite, complete, unsaturated patches with positive
   amplitude, a converged fit and no active parameter bounds.
   Use the median fitted shift and width in that image.
3. On a 15 × 15 patch fit the three fixed profiles simultaneously
   with a tilted sky plane by ordinary least squares, without
   clipping or a positivity constraint. Record rank and conditioning.
   For each five-image comparison require all five images, at
   least three shared reference stars and positive total baseline.
   For each image divide the comparison-star amplitudes by their
   respective medians over the baseline images. Divide the three
   target amplitudes by the median of those ratios. A loss is the
   median baseline amplitude minus the event amplitude, divided
   by the sum of the three median baseline amplitudes.
4. As a null check treat each of the four comparison images as
   an event against the other three. In each such comparison
   also inject a loss of 10% of total baseline light at each
   position in turn. For the injected image use each individual
   reference star's fitted shift and width in turn, keeping
   extraction fixed. Report how often the largest fitted loss is
   at the injected position and how often a null produces as large
   a target loss as the actual visit. This probes misregistration,
   seeing variation and observed noise. The injected loss is a
   stress test of the optics, even when larger than a neighbour's
   estimated flux. The resulting trials share images. They cannot
   be counted as independent detections or interpreted as probabilities.
5. Report signed components per exposure, median within each cycle,
   then median over cycles. Include rejected patches, missing images
   and failures to discriminate. Use every eligible exposure.
   Do not select by observed depth or favour a particular source.
   An unstable localization remains unresolved.
