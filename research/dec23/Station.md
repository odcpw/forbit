# Station checks · 23 December 2026

## Where did the space go?

The same Kepler reviews were being regenerated as their calibration and catalogue evidence changed. The first pass of [revision packing](../../station/revisions.py) stored 300,886 superseded drafts, originally 10,393,627,089 bytes, in a 178,352,128-byte database. That recovered 9.51 GiB before other archive activity.

The half-hourly archive job groups incomplete, explicitly ineligible drafts by target. It checks each identity and verifies a byte-for-byte round trip from committed SQLite storage before retiring the loose copy. Current packets, expert records and recent writes are protected. The Kepler writer and the compactor share a short write lock while the current references are checked. This archive contains historical evidence and needs the same backup treatment as the original files.

From the station checkout, preview eligible revisions with the first command. The second restores a particular revision using its original digest.

```sh
.venv/bin/python -B station/revisions.py
.venv/bin/python -B station/revisions.py --restore "$DIGEST"
```

A later integrity check passed and all 256 randomly sampled archived drafts replayed with their original hashes. At 82.99 GiB, a dry run found only 179 MiB of additional eligible FITS inputs. Headroom therefore depends on continued compression and what becomes eligible as inputs age.

The existing archive budget is 100 GiB. Earlier checks stop bulk intake above 94 GiB and protect follow-up capacity. These are cooperative checks, not a filesystem quota. Compaction slows growth but cannot make permanent evidence free. The desktop probe warns at 92 GiB and also reports stale local or SkyBoT checks. The test inputs for the two image studies are pinned against retirement.

## Local asteroid identifications

[The local job](../../station/local_match.py) refreshes the [MPC orbital catalogue](https://docs.minorplanetcenter.net/tutorials/notebooks/mpc_tutorial_orbit_plotting/) after three days and refuses a catalogue older than seven days. It runs on one CPU core at most, every half hour, with a separate 256 MiB limit on the match database. It covers seven days of positive-score broker alerts, expires matches after nine days and reports through the private fresh-observations endpoint. It cannot reject or promote a candidate.

The station builds [the numerical integrator](../../station/perturb.cpp) with the command in [deploy](../../station/deploy). We integrate heliocentric states with direct and indirect perturbations from eight planets and the Moon, using [JPL gravity parameters](https://ssd.jpl.nasa.gov/astro_par.html) and built-in Astropy positions. A tree at the middle of each hour supplies a short list within 480 arcseconds. We then apply a local expansion with light-time correction at the recorded epoch and [observatory location](https://www.minorplanetcenter.net/iau/lists/ObsCodes.html). The 30-arcsecond radius gives possible matches, without an orbital covariance or a false-association probability. Extremely fast movers, missing epochs and non-elliptic orbits can be missed.

* **Independent position check.** We locked twelve distinct numbered ZTF triplets without a SkyBoT result, each with exactly one local suggestion at every exposure. All 36 alert positions came within 0.554 arcseconds of [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html). These are selected positive examples. For the same bodies [predictions one to three years earlier](residuals.json) differed from JPL by at most 0.130 arcseconds. These are two orbit solutions that can share observations. The separate F51 forecast experiment withheld measured positions.
* **Failure and repair.** A comparison to saved SkyBoT answers found a missed asteroid, 152742. Its perihelion is about 0.229 au, outside the initial numerical cutoff. We now group orbits by perihelion and integrate the innermost group in steps of at most 45 minutes. The repaired result is 0.866 arcseconds away. This is a regression case. We also corrected the extended [packed number](https://docs.minorplanetcenter.net/mpc-ops-docs/designations/packed-designations/) decoder in the comparison.
* **Rerun.** The [snapshot](overlap.json) used 1,601,128 of 1,602,935 catalogue rows. In 153.59 seconds it screened 210,207 ZTF alerts and 142 Rubin alerts. The seven-day window had rolled forward since the first pass. ZTF starts with single detections classified as asteroids. Rubin requires an unassigned faint trail. Never compare their match fractions as detection rates.
* **Historical comparison.** Among 7,395 overlapping ZTF alerts, both checks proposed matches on 7,231 and the local search alone on 164. All 7,022 cases with a single explicitly numbered match in each agreed. The overlap is selected, contains repeated observations and helped diagnose the implementation. The 164 are unresolved differences. Empty SkyBoT responses count as outages.

The [audit](../../station/asteroid_audit.py) samples and locks the 12 tracks before lookup. Replay the locked comparisons with the tracks digest in [the ledger](seals.sha256). Run the [overlap query](overlap.py) to inspect the current window. Original identities and cached responses stay private. Only aggregate measurements and public numbered-body residuals are included.
