# Where will a moving object stay on the detector?

**Using all three nights’ masks more than doubled usable sky area in this sample. Detection remains unresolved.** Only two of twelve new southern Pan-STARRS fields had three usable nights. The field with the largest gain in coverage produced zero bright recoveries. This was a development experiment, with no promotion or discovery claim.

![Three-night coverage of two fields, showing the predicted fraction of moving paths that remain measurable at each candidate position](coverage.svg)

## Results at equal search budgets

Each strategy proposed 68,040 motion templates across the two usable fields. The center strategy ignored masks when choosing a location. All strategies honored the masks during measurement. The table counts a bright recovery only when the injected source and both forecasts had valid coverage, the orbit matched the true trajectory and the predicted position passed the independent night-three flux check.

| Location rule | Covered trajectories, all 12 fields | Coverage in the two usable fields | Effective area | Comparable bright trials | Bright recoveries |
|---|---:|---:|---:|---:|---:|
| Center | 1,711 / 24,576 | 41.8% | 13.37 arcsec² | 4 / 16 | 0 / 16 |
| First two masks | 2,690 / 24,576 | 65.7% | 21.02 arcsec² | 8 / 16 | 3 / 16 |
| All three masks | 3,837 / 24,576 | 93.7% | 29.98 arcsec² | 15 / 16 | 1 / 16 |

- Relative to the first two masks, planning with the third gained 1,341 paired trajectories and lost 194. An independent check projecting all paths with Astropy WCS reproduced the three coverage totals. Simulated trajectories share two fields, so they cannot establish survey-wide gains.
- All three strategies recovered zero faint injections. The central strategy also accepted one bright continuation with incomplete source coverage, excluded from the table. Under the three-mask strategy, 15 bright cases had a correct early fit and comparable forecasts, six forecasts landed within tolerance and just one passed the brightness check. This shortfall warrants testing trajectory uncertainty and sensitivity on new fields.
- With all three masks, none of the 15 tested crossing controls or 15 tested missing-source controls passed. One case of each type lacked prediction coverage. Neither blank field triggered an alert. These samples are too small to calibrate false alarms.
- Of 135 planned products over 36 scheduled dates, the early exit skipped 37. We verified 98 individual cutouts over 26 dates totaling 521,579,520 bytes. Nine fields lacked at least one of the first two visits. One more lacked the third. The ledger’s `requested_dates` counts the original schedule before the early exit.
- We inspected a pilot planning map and adapted the acquisition procedure during this run. Independent evaluation draws check the numerical coverage prediction, while the observed fields still count as development data. The next decision requires new fields, fixed acquisition rules and a predeclared recovery endpoint.

[Coverage ledger](coverage.json) · [Motion replay](summary.json)

## What changed

The [PS1 service documentation](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService) explains that an exposure listed for a skycell may leave the requested location completely blank. The [skycell layout](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812317/PS1%2BSky%2Btessellation%2Bpatterns) also limits how far a moving source can travel inside the same tile.

- [Acquisition](survey.py) drew 180 southern pointings and then another 120 with lower priority. All use uniform area proposals over declinations −26° to −5.5°, absolute southern ecliptic latitude at least 12.5°, and rejection against prior sky masks. We favored short, disjoint sequences with extra exposures. No gap exceeds 14 days, the first two visits span at most nine days, and the entire sequence spans at most 16 days. The total planned image budget was capped at 960 MiB.
- For each sequence, compute a nominal circular path at 40 AU and shift the common field anchor to put the midpoint of its two endpoints near the true skycell center. Move each 1,152 × 1,152 cutout along that path. Recheck each actual pointing against the exclusion list. A separate Astropy audit verified the directions and all 36 scheduled dates. The nearest earlier motion pointing was 2.61° away. The nearest recorded stellar exclusion was 0.43° away.
- We added an early exit during acquisition after observing how many warps had large holes. Four already started sequences retained their full planned requests. For subsequent sequences, a night with no usable triplet cancels the remaining downloads for that field. Failed sequences contribute zero to all policies. Product counts describe distinct observations. Retried or interrupted transfers can consume additional bandwidth.
- [Site planning](coverage_map.py) uses the [earlier image quality and exposure rules](../../round-seven/motion/reduction.py). Each retained frame must have at least 40% finite pixels. Choose the three admissible exposures spanning the longest interval on each night, separated by at least eight minutes and spanning at least 30 minutes. Erode each finite-pixel mask by a radius of 18 pixels, also excluding edges. Require the three eroded masks to overlap on at least 500 pixels. The orbit must land on the common mask at every exposure for sky subtraction. These are geometric validity masks derived from the science cutouts. They do not model every detector artifact, limiting magnitude, seeing change or blend.

## How the heat maps work

All policies share the same acquisitions and exposure triplets. Each may select one 4″ × 4″ search cell per field. The candidates form a 37 × 37 lattice, spaced 6″ apart in each axis. We use a physical prior over inverse distance from 1/44 to 1/37 per AU, circular-speed multiplier 0.97–1.03, tilt ±0.25 radians, radial fraction ±0.04, and a uniform position inside the cell.

For candidate cell $s$ and trajectory draw $i$, set $I_{sij}=1$ when all three visits within night $j$ have usable apertures on the predicted path. The estimated coverage over the first $k$ nights is

$$
\widehat C_k(s) = \frac1{256}\sum_{i=1}^{256}\prod_{j=1}^{k} I_{sij}.
$$

The product is taken **inside** the sum. The same orbit must survive every mask. Multiplying marginal single-night coverages would discard that dependence. During planning we translate the 256 common central trajectories on the tangent plane to candidate sites. The central policy uses zero offset. The early and complete policies maximize the two-night and three-night estimates respectively, breaking ties toward the center.

We save all maps and choices before drawing evaluation states or searching image flux. Then we repropagate 2,048 new trajectories per field and policy using the actual offset in the physical initial state. Identical random variates pair the policies within each field. We estimate the effective sky area by summing 16 square arcseconds times the retained fraction at the chosen cell of each field. The maps show a grid of alternatives. Their full footprint was never searched for objects.

## From coverage to recovery

[Search replay](search.py) passes each chosen cell to the [previous two-night search and third-night forecast](../../round-eight/motion/README.md), keeping its template grid, clipping, threshold, positional tolerance and crossing controls. Each supported field gets eight fresh paired draws for each policy, without rejecting inconvenient masks. The injection orbits use velocity Verlet and include observer motion, parallax and differential light travel. Different policies evaluate different sky locations with the same physical draws. Only nights one and two enter the fit. Night three contributes a binary coverage map during planning, then a single forecast check per method. Both the orbital and straight-line predictions need covered apertures for this check. No local search around the predicted location is allowed.

The planning step incurs additional geometry calculations. All three searches receive the same proposed trajectory budget. Some cases have no supported template or no usable forecast. Missing coverage cannot confirm or refute a real source. These fields and dates are spent for future blind validation.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md). From this directory with the original private motion archive as `ROOT`, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI coverage_map.py "$ROOT" | cmp - coverage.json
python -BI atlas.py "$ROOT" | cmp - coverage.svg
python -BI search.py "$ROOT" | cmp - summary.json
```

For a separate development sample, prepare a new private motion directory outside the checkout. The collectors require previous private archives and current histories from the [station motion snapshot](../../round-five/motion/history.py) in `$ROOT/recent.json` and [stellar snapshot](../../round-five/exposure.py) in `$ROOT/../history.json`. Include all recently used pointings and dates in the exclusions before any new scientific comparison.

```sh
python -BI survey.py "$ROOT" --freeze "$FIVE/motion" "$SEVEN/motion" "$EIGHT" --fetch
python -BI coverage_map.py "$ROOT" --freeze
python -BI search.py "$ROOT"
```

The public aggregates omit individual targets, observing dates, detector files and random acquisition keys. [The atlas](atlas.py) displays anonymous relative offsets only.
