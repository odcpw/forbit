# Can orbital curvature break two-night ambiguities?

**Development only, 15 December 2026.** We retrieved 99 new PS1 exposures over 13 previously unused fields and 26 disjoint dates. The comparison used planted moving sources on actual images. The small number of independent fields and the incorrect links prevent any promotion. No real astronomical discovery is claimed.

## What worked and what failed

Of the 13 attempts, 6 lacked enough usable exposures, 1 had no common search path and 6 offered at least one path for both models. The scoring denominator includes the block with no common path. Each model had 1,161,546 jointly supported templates out of 2,158,541 proposals across the processed blocks. The two model banks shared matched apparent endpoints and the same pixels. Their maximum predicted discrepancy at an exposure was 0.243 arcseconds.

| Signal or control | Cases | Accelerating orbit | Straight line |
|---|---:|---:|---:|
| Faint recoveries | 56 | 15 | 14 |
| Faint wrong links | 56 | 6 | 6 |
| Bright recoveries | 56 | 22 | 24 |
| Bright wrong links | 56 | 5 | 5 |
| Unmodified sky alerts | 7 | 0 | 0 |
| Single night alerts | 56 | 2 | 2 |
| Swapped nights alerts | 56 | 8 | 8 |

The 56 trajectory draws reuse the same fields at both brightness levels. Only 33 draws have safe aperture centers at all six exposure times. A nearby valid template can still meet the one-arcsecond tolerance. Choosing the cell from detector masks increased the count of supported center trajectories from 2,460 to 4,125. Those overlapping paths do not count as independent examples.

The [aggregate ledger](summary.json) records the common support, missed geometry and paired differences. A third night or more widely separated visits within a night could test whether short arcs tied to different objects are being linked. The present pilot supplies zero blind validation blocks. Exclude all 13 attempts and all 26 dates from future validation of this method.

## Which sky was fresh?

[Selection](collect_fields.py) started from 64 new pointings, with area-uniform proposals over declinations −20° to +65°. Each selected pointing had to lie over 11° from previous ZTF positions, the earlier motion fields, the instrument probe and **all 64 previous PS1 proposals**, and over 6° from any other new pointing. The pilot required |ecliptic latitude| ≥12° to leave the ecliptic region for the transit team. We excluded dates from complete and partial ZTF acquisitions, the format probe and all 32 earlier PS1 attempts including the four [expanded fields](../../round-six/motion/README.md). We verified disjoint dates and angular separations separately with Astropy.

We preferred the shortest nonoverlapping pairs of nights from the [Pan-STARRS1 warp archive](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812337/PS1%2BWarp%2BImages). For adjacent dates we requested coverage at 8 arcseconds per hour, or 5 arcseconds per hour for a two-day gap, with a six-minute allowance on the span and [the previous size calculation](../../round-six/motion/plan.py). This study used 960–1,280 pixels per side. We froze positions, dates and image sizes before downloading any new pixels.

[Reduction](reduction.py) checks the time scale and mid-exposure UTC dates using the [MAST time conventions](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391). We require nominal and measured start times within five seconds, at least 40% finite pixels, a plausible seeing width and three exposures per night separated by ≥8 minutes and spanning ≥30 minutes. The longest eligible triple wins on each night. An initial affine projection missed its 0.05 pixel tolerance on one wide field. We replaced it with a quadratic mapping fit at nine nodes and require agreement with all six full sky coordinate transformations to 0.001 pixel at 36 separate locations. A trial aperture must be at least 18 pixels from nonfinite pixels and edges, with at least three usable visits for sky subtraction at its location.

## How the search works

* [Orbits](orbits.py) use the [MPC F51 site coordinates](https://minorplanetcenter.net/iau/lists/ObsCodes.html), Earth's rotation and Astropy's built-in Earth and Sun ephemerides. Each track includes observer parallax, solar gravity and iterated differential light travel time from a central emission epoch. The injection integrator uses 16 velocity Verlet steps. The search uses a second-order propagation from the initial state. We omit planetary perturbations, chromatic refraction and instrumental astrometric systematics. This is a two-night geometric approximation. A separate DOP853 integration checked 336 geometric positions sampled across the usable schedules. It agreed with the injected propagator to within one microarcsecond under the same force and observer assumptions. This checks numerical propagation only.
* The grid has 97 inverse distances from 1/65 to 1/20 per AU and 11 tilts of a circular velocity from −0.6 to +0.6 radians about the local radial axis. The straight-line comparator connects the **same two apparent endpoints** at the earliest and latest exposures. This isolates curvature within the observing windows. Both methods inherit the same physical endpoint prior.
* The first three fields gave no supported comparison, so we changed the pilot to choose one cell using masks alone before scoring a viable field. At 49 possible centers on a 4-arcsecond grid extending ±12 arcseconds per axis we count trajectories with support under both models, keeping the center with the most. Each model then searches the same 17 × 17 midpoint grid at 0.5-arcsecond spacing around that center. Each gets 308,363 proposed paths per six-frame block. Both score only the intersection of supported templates. A shared cell shifts each path on a local tangent plane. The choices and the fixed injection seed make this a development study.
* [The pilot](pilot.py) filters real images by the difference of seeing-matched and broad Gaussians, scales by robust dispersion, and subtracts the temporal mean at each usable position. The synthetic sources use a Gaussian profile sampled three times across the exposure trail. We add the spatially filtered source response by linearity before temporal subtraction, holding real-frame noise scales fixed. Nominal peak responses of 5 and 8 refer to spatial-filter dispersion before subtraction. This specifies neither magnitude nor calibrated detection significance. Source shot noise, variable seeing across an exposure, true source colours and detailed PSF asymmetries are outside the model.
* For each candidate, clip each standardized sample to ±6, sum the three samples on each night and divide by √3. Choose the path with the highest weaker-night score. Require that score to reach 6. A recovery must also be within one arcsecond of the planted path at **all six times**. An accepted path outside tolerance is a wrong link.
* On each processed block, inject eight off-grid bound trajectories at both response levels. Draw inverse distances uniformly between 1/60 and 1/22 per AU, tilt within ±0.55 radians, tangential speed from 93% to 107% of circular and radial speed within ±8% of circular. Draw positions within the same 8 × 8 arcsecond search cell. Keep all draws, including those outside available masks or lacking a good template. Controls use the unchanged sky, a bright source on one night only, or one orbit on the first night and the next orbit on the second. Swapped paths can accidentally mimic a single track. Blank skies can contain real sources. These control alerts quantify review burden for the pilot, with no adjudication of astronomical reality.

## Private replay

Use the [scientific Python environment](../../round-four/README.md). Set `BASE` to the [original round-five motion reserve](../../round-five/motion/README.md) and `NEW` to this separate private motion directory. From this directory run

```sh
python -BI pilot.py --base "$BASE" --root "$NEW" > "$NEW/check.json"
cmp "$NEW/check.json" summary.json
```

For a separate acquisition create an empty private directory outside the checkout. Save an up-to-date station history there using the earlier read-only helper. Do not overwrite the original history or reuse this pilot as blind validation.

```sh
umask 077
test ! -e "$NEW/recent.json" &&
  ssh -o BatchMode=yes -o StrictHostKeyChecking=yes "$HOST" \
    'cd ~/.local/share/forbit/station && python -BI -' < ../../round-five/motion/history.py > "$NEW/recent.json"
python -BI collect_fields.py --base "$BASE" --root "$NEW" --fetch
```

The data remain private. Exact replay uses the original acquisition seed, archived listings, histories, frozen selection, FITS files and receipts. A separate seed gives a different result and can overlap the pilot. Exclude all its dates and pointings before future validation.
