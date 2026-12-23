# Which member of a close pair carries a known clock?

This is a two-choice localization experiment. We know a frequency and two plausible Gaia positions in each field. The algorithm must choose the position that varies at this frequency. The reference is an independent Gaia catalogue assignment, which itself can be wrong. This test measures agreement with that reference. It cannot establish planet identity, the absence of a third source or a survey false-alarm rate.

## Before requesting any pixels

Use the two [Gaia DR3](https://gea.esac.esa.int/archive/) metadata queries [for eclipsing binaries](slice.adql) and [for nearby objects](stars.adql). The source-ID interval selects one southern sky region. Freeze the [selection](select_fields.py) and [roster](fields.json). Exclude stars within 6 arcminutes of earlier exposure inventories and 24 arcminutes of earlier field centres, including the previous TESS trial. The exclusion is limited to recorded exposures. Require a frequency error at most 0.0001 cycles per day, no recorded companion closer than 6 arcseconds to either position, and use the nearest eligible rival 10–50 arcseconds away within 2.5 Gaia G magnitudes. Exclude rivals flagged as variable. These neighbour checks are limited to the queried sky interval and G below 16.8.

Use the 13 southern primary-mission TESS target lists for an approximate footprint. Choose the earliest pair of sectors closest to four sector numbers apart, allowing 3–5. Use all 32 eligible fields. Never replace a withheld field or switch sectors. Centre each 9 by 9 pixel [TESScut](https://mast.stsci.edu/tesscut/) on the midpoint, presenting positions in right ascension order with proper motions. Leave source IDs, magnitudes and labels out of the inference inputs. Commit their hash before fetching images. Only merge the answer key after sealing the predictions. This is operator-controlled separation. Public sky coordinates could reveal the answer if looked up again.

Hash the original cutouts as opaque bytes. Before looking at flux, lock the sector identity, TDB times and quality-zero row indices, detector coordinates and change in position angle. Use the aperture WCS and Gaia proper motions propagated from 2016.0 to the visit midpoint, defaulting missing motions to zero. Require at least 600 finite timestamps spanning 17 days, monotonic times and both stars at least a pixel from the edge. A field with either visit unavailable or invalid counts as held for all pixel methods. Reject any nonfinite value in the selected flux cube. Keep the entire enrolled denominator.

## Fixed pixel calculation

The starting point is the frequency localization idea in [Higgins and Bell](https://doi.org/10.3847/1538-3881/acb20c). Our comparison uses a simplified response model and a reciprocal prediction test across visits. It does not run or benchmark their package.

At each star position, integrate a circular Gaussian over each pixel boundary with widths 0.60, 0.78 and 1.00 pixel. Project out the six spatial polynomial terms through degree two and normalize to unit length. Fit the resulting temporal projections with sine and cosine terms for the first four harmonics, together with separate cubic trends on either side of the visit midpoint. Convert the [Gaia frequency](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_eclipsing_binary.html) from cycles per TCB day to cycles per TDB day. Fix one reference epoch, BTJD 1500, for every sector. No phase shift, frequency optimization or gain adjustment between visits.

For a candidate star let a and b be its two eight-component vectors of fitted coefficients. The one-visit score is the squared norm. Predicting b by a rather than zero reduces squared error by twice their inner product minus the squared norm of a. Averaging both directions gives

    J(a,b) = 2 a·b − (||a||² + ||b||²)/2.

This penalizes changes in phase and amplitude, including changes caused by an imperfect response model. Compare the two stars at width 0.78 using each visit and J separately. The highest score wins, with exact ties held. Report the number correct, wrong and held for every method, with the brighter Gaia G star as a simple baseline. Count early and joint gains and losses on the same scored fields. Break out cases where the reference star is fainter, and separations below 21 arcseconds.

For a guarded decision require all three widths, both visits and the reciprocal scores to agree. Require 30–150 degrees of rotation. For each width require positive J above every competing score from 15 unrelated frequencies on either star. Choose those frequencies plus one separate placebo using the fixed deterministic generator in [localize.py](localize.py). Keep their first four harmonics at least 0.08 cycles per day away from the first four true harmonics. Use the same rule and same 15 competitors for the placebo. A placebo decision on either star counts as a trigger. No selection by trial accuracy.

**Research only.** One region shares instrumental effects and the candidates have strong known variability. Any apparent improvement needs a new region, comparison with a calibrated response model, crowded fields and weak sources before a production proposal.
