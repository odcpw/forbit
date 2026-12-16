# Study C · Where will a real slow object be?

**16 December 2026.** A constant-motion extrapolation put **86 of 106** earlier measurements inside the search area. A bound-orbit ensemble put **84** inside the same area budget. Requiring success on both withheld dates gave **41 of 80** for each method. The more complex forecast failed to improve the primary result. The study stops at feasibility.

[The previous experiment](../../round-eleven/motion/README.md) placed simulated trajectories in real images. This test used measured positions from Pan-STARRS observatory F51. We published the [protocol](Protocol.md), [code](forecast.py) and [digests](lock.json) in `a98b6e6` before comparing forecasts with the answers. Both withheld positions were predicted from the same anchor alone. The earlier night never updated the later prediction.

## Who qualified?

We sampled 160 known objects from a [JPL list](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html) of 1,049 numbered trans-Neptunian objects, excluding one used to check the API format. All 160 [MPC observation requests](https://docs.minorplanetcenter.net/tutorials/notebooks/mpc_tutorial_api_observations/) returned measurements. Of 16,970 F51 optical records, 16,742 remained after removing 227 outside the date window and one invalid or deprecated record.

| Disposition in selection order | Objects |
|---|---:|
| No retained F51 observations | 27 |
| No three-position anchor of the required duration | 1 |
| No measured earlier date within nine days | 13 |
| Lost all options to historical dates | 3 |
| Lost all remaining options to another selected object’s dates | 6 |
| Selected anchor outside 1–8 arcseconds per hour | 4 |
| Assigned to prediction | 106 |

All 292 dates were distinct across objects and disjoint from the prior motion date mask. There were 62 earlier nights with at least three measured positions. Of the 80 cases with a third night, 32 had three or more positions on all three nights. The sample deliberately favors known objects with published detections. The predictor received timestamps, including the withheld exposure times. It received no names, ephemerides or withheld coordinates. Shared custody makes this a development test.

## Position containment

Each method had up to 36 cells of 10 by 10 arcseconds per date. The score uses the first measured position of each withheld night. One anchor produced no bound trajectory, counted as a miss on each date. The two forecasts used the same tangent plane.

| Outcome | Cases | Both | Linear only | Orbit only | Neither |
|---|---:|---:|---:|---:|---:|
| Earlier night, primary | 106 | 79 | 7 | 5 | 15 |
| Third night | 80 | 49 | 3 | 5 | 23 |
| Both dates for the same object | 80 | 35 | 6 | 6 | 33 |

Equal area leaves download cost, computation and incorrect links unmeasured. A position inside a predicted patch does not establish a pixel detection or a precovery. These results cannot estimate the yield on unidentified survey alerts.

## Can we inspect the missing night?

The [PS1 archive](https://ps1images.stsci.edu/ps1image.html) returned metadata for all 145 dates inside the existing reader’s query window. Only six earlier nights and five later nights had a qualifying sequence. We requested 43 warp images and checked their timestamps, geometry and finite pixels without scoring flux.

| Archive outcome | Earlier | Third |
|---|---:|---:|
| Outside the reader’s time window | 23 | 18 |
| No sequence passing the reader’s cadence and metadata rules | 77 | 57 |
| Failed geometry or timestamp check | 3 | 2 |
| Passed the three-image patch check | 3 | 3 |

No object passed the patch check on both withheld dates.

The audit uses the first measured position to check archive access after reveal. Three usable central masks with one matched exposure confirm local coverage. They do not establish a clean moving path, usable sensitivity or successful linking. Experiments 06 and 09 therefore leave the detector and treatment of missing data unchanged. A missing image supplies no evidence against a trajectory.

## Reproduction

From this directory in the [research environment](../../round-four/README.md), recount the paired [votes](votes.json), check the [image audit](availability.json) and verify the locked sources.

```sh
python -BI holdout.py | cmp - report.json
```

Each vote list contains an earlier night followed by the third night when present. `three` marks at least three measurements, `empty` marks an empty bound ensemble and `linear` and `orbit` flag containment. The image audit follows the same case order.

For a custodian replay set `ROOT` to the private observations and cached PS1 responses and `HISTORY` to the prior motion archive. The first command reconstructs masked questions and reruns both predictions against the committed digests. The second checks cached images offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI holdout.py --private "$ROOT" --history "$HISTORY" | cmp - votes.json
python -BI archive.py "$ROOT" | cmp - availability.json
```

The original acquisition used `python -BI collect.py "$ROOT"` followed by `python -BI holdout.py --freeze --private "$ROOT" --history "$HISTORY"`. After the lock was published we filled the archive cache using the existing PS1 reader with three workers. `python -BI archive.py "$ROOT" --fetch` can populate it serially. Archive contents change. A new sample needs a separate lock and results. The public recount omits the private identities, coordinates, observation links and images.
