# Physical attribution observations

**Quarantined. Zero admissions.** The [prospective trial](../../round-four/physical/plan.json) needs 150 independent binaries, 150 blends and 2,000 planets with adjudicated truth and independently established event positions. All counts here are **gross, before the separate prior-use audit**, including its TESS benchmark and sky-overlap exclusions. A spectrum, a sector and a catalogue match can all describe the same star.

## What was acquired

* **59 candidate planet hosts** with 5,531 usable radial velocities in m/s from the [TESS–Keck Survey](https://doi.org/10.26093/cds/vizier.22720032). Each has at least eight distinct timestamps on one instrument. We required a unique [TOI to TIC mapping](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html) and a [NASA transiting system](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) within 3 arcseconds on that TIC. The join is host-level. Those velocities may also have informed the published planet confirmation.
* **382 candidate detached binaries** with 486 velocity records in km/s from [Shi et al.](https://doi.org/10.26093/cds/vizier/bb-8r-t). Each had one [ASAS-SN detached match](https://doi.org/10.26093/cds/vizier/bg-g5-24e) within 2 arcseconds and period agreement within 0.1%. We checked [TESS binary periods](https://doi.org/10.26093/cds/vizier.22580016) where uniquely matched. Repeated entries share a nominal time in Shi's first table. We never pair velocities with a second table by row order.
* **418 direct [LAMOST DR11](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/V/162?format=html) records** carry spectrum IDs, velocities, uncertainties and integer observing dates for 330 of the 382. Sixty have at least two dates and none have eight. These records can reuse spectra above. Keep them separate and obtain precise exposure times before fitting orbits.
* **28 [TESSCut](https://mast.stsci.edu/tesscut/) sector cubes** from 32 attempts across 16 high-ecliptic-latitude hosts. We requested 7×7 pixels from the earliest and latest available sectors in 1–26. Twelve hosts have both sectors. Eleven have a change of detector orientation of at least 20° modulo 180° and quality-zero timestamps near a nominal event in each sector. The ±min(0.02 d, 5% of period) window uses the shortest listed planetary period or binary conjunction. Epoch scales and timing uncertainties still need reconciliation. We did no depth or centroid fitting.
* **16 [Gaia DR3](https://doi.org/10.26093/cds/vizier.1355) fields** each have one source with measured proper motion extrapolating within 2 arcseconds of the J2000 position. Sources lacking motion, crowded fields and shared catalogue errors can still mislead. This check cannot identify the variable independently.

## Repeat privately

Use Python 3.11+, NumPy, SciPy and Astropy. Keep the entire output outside Git. Before collecting, supply any known prior positions as a JSON array of degree pairs in `DIR/exclusions.json`. This run used 1,355 positions, a 360-arcsecond separation from them and other selected scenes, and broad masks around the original Kepler field and ecliptic. These filters alone cannot establish freshness.

```sh
python -BI collect.py --root DIR
python -BI collect.py --root DIR --images 8 --dr11
python -BI collect.py --root DIR --offline
```

The first command obtains bulk tables and freezes a private random order. The optional second command sends public coordinates and catalogue designations to the archives, at most 20 pilot hosts per group for imaging. The last command checks hashes, reconstructs the roster and verifies the inventory locally. Preserve all manifests, raw files, the exclusion list and the random key together. A fresh directory samples current catalogues and can yield different counts. The collector never authorizes a trial.
