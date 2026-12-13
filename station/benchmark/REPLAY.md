# fOrbit · Kepler timing and period recovery

This CPU replay starts at six archived CUDA period proposals per case. It checks whether a wider timing correction helps when the initial search, observations and vetoes stay fixed. It also includes a development-only period selector. The code in this kit is MIT licensed. The licence does not cover third-party data, packages or station services.

## Reproduce the decision

Use Python 3.13 on Linux. The reference used Python 3.13.15. For best reproducibility use one BLAS thread. Start in the unpacked directory.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python replay.py --verify-only
.venv/bin/python replay.py --split development --limit 2
.venv/bin/python replay.py --split development --rank
.venv/bin/python replay.py --split holdout
```

The first command after setup checks the file manifest and recomputes the paired verdict from saved outcomes. The remaining commands fetch public Kepler light curves from MAST, verify SHA-256, star ID and quarter, and repeat the CPU fits and decisions. Expect about 2 GB in `kepler-cache`. Use `--cache PATH` to share an existing cache. For repeated runs add `--offline` and optionally `--workers 2`. The program stops on a missing input or a changed measurement. Numerical differences across builds can also fail an exact comparison. Only complete runs reproduce group results.

## What was tested

The 1,000-host roster contains 800 development stars and 200 one-use validation stars, including fixed coverage exclusions. Each usable star supplies one real light curve and three related cases. They share a host. Fit only Q9–11 and score the predicted signal on Q12–14. These are short-period controls on standard LLC products. They do not calibrate survey-wide false alarms, long-period completeness or the probability that any candidate is a planet.

* `holdout.json` gives the prespecified gate. Both confirmed-host tests must pass, including the subset with no earlier ordinary survey screen. The two groups overlap. This was an internal holdout with public labels. The 200 stars are now spent for model selection.
* `panel.json` records the roster, coverage exclusions, public input hashes and early proposals. `reference.json` holds measurements for 50 and 200 ppm, in that order. `origin.json` records the source hashes, lock and station receipt. Check the ZIP against an independently supplied digest. Internal hashes alone do not prove provenance.
* `decision.py` tests the paired gains and losses. Equal numbers of negative passes can conceal swaps. Report the discordant counts as well as the rates. Zero extra passes is a veto rule, not proof of equal risks.
* `period_rank.py` fits a common positive depth with Student’s t errors across early events. It can also use the saved early Astropy proposal from `run.baseline`. `ranking.json` compares this combined experiment against the original 50 ppm method. The experiment never selects a method on validation hosts.
* The extracted detector functions replay the local fits from the saved period candidates. This package does not regenerate the GPU search grid. `run.py` is imported for the original data preparation and injections. Use `replay.py` as the entry point.

Credit NASA, the Kepler team, [MAST](https://archive.stsci.edu/kepler/) and the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). See [Thompson et al.](https://doi.org/10.3847/1538-4365/aab4f9) for the separate DR25 catalogue analysis.
