# fOrbit Kepler recovery challenge

A small open benchmark for testing whether transit searches recover known periods and reject plausible impostors. It runs on a CPU with Python 3.13. The MIT license covers the benchmark code and documentation. Observatory services, data rights and third-party dependencies are separate. No account, GPU or access to the station is needed.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py > baseline.json
.venv/bin/python run.py --offline > repeat.json
```

The first run fetches 48 public FITS files from MAST into `kepler-cache`. A missing quarter, a changed file, a mismatched target or insufficient data stops scoring. Pass `--cache PATH` for a different cache. Compare the JSON `summary` and inspect each row. The station export includes `results.json` with this baseline and the station GPU screen on the same challenge. The latter uses a separate CUDA implementation and different search bounds and vetoes. Only the CPU reference implementation is in this kit.

## Frozen sample

The exact [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/API_cumulative_columns.html) TAP query, dates, KOI dispositions and file hashes are in `controls.json`. The first six candidates in ascending KIC order per disposition were selected with measured depth 1,500–12,000 ppm, period 1.5–6 days and a non-null score. False positives additionally require the stellar eclipse flag. Use the archived manifest even if a disposition subsequently changes. The first two available [MAST Kepler](https://archive.stsci.edu/missions/kepler/lightcurves/) quarters from Q9–11 select the signal. The first two available from Q12–14 test it without re-centering. This is a deliberately small, deep and short-period challenge. These data and labels are public. Reserve new stars before comparing tuned methods.

Each target supplies one observed case, a quarter-local block resample of clipped residuals, a limb-darkened planetary transit and a diluted binary with a secondary eclipse. The injected cases share a noise realization. The simulations use a solar host, circular orbits, 11 exposure samples and [batman](https://doi.org/10.1086/683602). They cover a restricted range of alternatives. No injected or resampled series enters the station search queue.

* **CONFIRMED and PLANET** count passing detections at the correct period within 0.02%. Aliases miss.
* **FALSE POSITIVE, BINARY and BLOCK** count any pass. Lower is better. A pass means a candidate survived this search stage.
* Each row group has a separate descriptive 95% Wilson interval. Group outcomes are paired by host. Never pool these trials or interpret the results as a survey-wide false-discovery rate, an occurrence rate or a planet probability.

## Challenge another detector

Import `run` and call `run.evaluate(cache_path, offline=True, detector=my_detector)`. The callable receives a 5 × N array with time (BKJD), normalized flux, scaled noise, a copy of normalized flux and quarter. Only use quarters ≤ 11 to fit period, phase and duration. Return a JSON-safe dictionary with `period` in days and `flags` as an empty list for acceptance or rejection reasons otherwise. Report search range, cuts, version, manifest hash, all failures and all five denominators. This is an open protocol. It cannot enforce blinding against a malicious participant.

Credit NASA, the Kepler team, MAST and the NASA Exoplanet Archive for observations and catalogue labels. See the [DR25 catalogue](https://doi.org/10.3847/1538-4365/aab4f9) for the survey's own completeness and reliability work.
