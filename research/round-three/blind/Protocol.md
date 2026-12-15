# Secondary event support · CoRoT 01

This test measures acceptance of fixed proposals on unseen instrument backgrounds. The false-depth example motivated the stress geometry. The two clocks are supplied, so this experiment cannot validate generating a candidate, real planet recovery, the full survey or the natural prevalence of the stress case.

Select 48 distinct monochromatic target identifiers by a fixed filename hash from each of LRa01, LRa02, LRc01 and LRc02 in the NASA ETSS CoRoT list. Keep the first retained position within 180 arcseconds. Record insufficient coverage, retrieval failures or missing positions in the original denominator. Require ≥1200 complete triples of consecutive good 512-second exposures spanning ≥75 days. Use spacecraft days and a 1536-second integration model. The programme and selection precede any use of test flux. The IRa01 format check is excluded. This is independent of Kepler sensor data. There is no claim of a complete cross-mission sky identity exclusion.

For every eligible host, pair a single-source injection with an identical scene plus a second source at the proposed clock. Do this once with natural sampling, once with an engineered gap train near the 2:1 alias. Scenarios share a host. Absence means no second injection. The underlying sky may have unrelated signals. Inject fixed trapezoids averaged over 20 exposure slices with clock uncertainties as in population.py. No clipping of the raw telescope noise or selection by signal strength. SHA-256 commit the code and thresholds first, then randomly generate and commit the labels, exact observation matrices and anonymous IDs. The scoring executable sees unlabeled matrices only. Seal all method decisions before reading the key. No interim comparisons or label-guided reruns. Local custody and separate processes, with no third-party timestamp or external blinding.

Use the previous full repeat and separated-centre gate as the baseline, with the new instrument cadence. Keep this baseline mandatory. Nominal is a diagnostic comparator that excludes all exposures overlapping the primary. Guarded is the sole challenger. Enlarge that exclusion by one integration time on each side to cover anchor timing error. Refit each event with a clean local constant and slope, use only the original separated cycles still estimable on that support, and require the original score, sign, two-half and phase-rank rules on that same set. Apply this to all sixteen phases. Count unresolved readouts as no acceptance. No variant switching.

One fixed readout. Require every safeguard below. The confidence calculations are one-sided 97.5% Clopper–Pearson limits conditional on the stated host model. Shared detector conditions can violate independence. Report counts by run as well.

* ≥144 eligible hosts overall, ≥30 per field.
* At least 72 baseline natural-pair acceptances. Upper bound on the fraction lost below 5%. A pair counts as a recovered injection only if the paired single was rejected by that method.
* At least 20 erroneous baseline acceptances in engineered single-source cases, lower bound on the fraction removed above 50%.
* Retain at least 90% of baseline acceptances on the engineered pairs with ≥30 baseline acceptances. Count losses even if the matched single was also accepted.
* No extra natural single-source acceptances and no overall increase in reviews.

The subset property makes the final safeguard an implementation check. Even a pass can support only a subsequent independent end-to-end challenge. No live adoption or specialist outreach.
