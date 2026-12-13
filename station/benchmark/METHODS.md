# fOrbit · short-period candidate research

This is an offline CPU experiment. The methods have no route to the operational detector, candidate queue or specialist outreach. The 200 hosts in the earlier timing validation remain spent.

## Reproduce

Use Linux, Python 3.13 and the pinned packages in this directory. Run from the unpacked folder. Review downloaded code before running it.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python method_report.py
.venv/bin/python method_report.py --challenge kepler-cache
```

The first command after setup checks the locked protocol, released seed, source hashes, roster separation, paired decisions and summary counts. The second downloads about 90 MB of public MAST products. It reconstructs the two injections and checks every saved period, fit and shifted control. Add `--offline` to require an existing cache. Exact floating point comparison can fail on other library builds.

To recompute all 792 development hosts, prepare the standard LLC cache with the inner kit's `replay.py --split development`. Run these commands from the outer directory with about 1.5 GB free.

```sh
unzip forbit-replay.zip
.venv/bin/python forbit-replay/replay.py --split development --cache kepler-cache
.venv/bin/python research.py --kit forbit-replay.zip --cache kepler-cache --out repeated.json --workers 2
cmp comparison.json repeated.json
```

The report includes software versions. New runs checkpoint by source, dependency and kit hashes. Use a fresh output name to force a full recomputation. The input kit supplies six archived GPU proposals per case. The CPU experiment never reruns that grid or alters GPU scheduling.

## How the search works

1. Fit the two early quarters separately with an exponential Gaussian process and a free continuum. Robust differences estimate white noise. Excess variance supplies the correlated term with a fixed 0.4-day timescale. The latent precision is tridiagonal, including across irregular gaps.
2. Search the precision-weighted residuals with a Fourier sum of finite-width boxes from 1.2 to 7 days. Spread each sample across adjacent time bins and leave gaps empty. Search two duration families and refine competing peaks on the exact timestamps with Astropy. The development experiment also allows the old proposals inside this band. The independent two-signal exercise receives no old proposals.
3. Integrate a positive common depth with a half-normal prior. Radius and surface gravity from the first early FITS header set a distribution over stellar density, transit duration and depth. Integrate over impact parameter, orbital speed scatter, depth scales and relative quarter gains. The log-radius and log-gravity scales are assumed (0.20 natural log and 0.20 dex), as are 20% duration scatter and 3% gain uncertainty. Missing metadata gets broader solar priors. These are sensitivity assumptions. They do not constitute measured stellar posteriors.
4. Remove overlap with each selected template by conditional Gaussian regression. Keep up to six distinct periods. Scores are local rankings conditional on the proposed period and phase. Only the first choice goes to the original 50 ppm timing correction and later vetoes. No retries on the later data. Proposal recall uses 0.05% relative error. A final planet recovery requires 0.02% and no vetoes.
5. Compare the first fixed template in later data to 31 displaced trains on the same flux. Shifts alternate by orbit and avoid the original window. These controls condition on the early choice. They cannot estimate a global false-alarm probability or distinguish periodic binaries from planets.

The development comparison mixes search range, generator and ranking changes. Its original GPU baseline spans 0.7–60 days. No single component gets credit for the whole difference. Negative controls and injections on the same hosts are paired. The extra six-peak CPU box comparison in the two-signal exercise uses the same 1.2–7 day range.

## Validation status

The separate diagnostic uses 48 previously unexposed comparison stars and a newly randomized pair of circular, limb-darkened transits. A hidden seed commitment and detector hashes were recorded before measuring the cases in commit `248ae23`. The stable inputs are in `plan.json`, `lock.json` and `result.json`. Unmodified light curves can contain signals. This is an internally blinded injection experiment with a limited depth and period distribution.

A development counter initially combined proposal recall and accepted detections. The corrected reporter separates them and checks the paired totals. The archived `frozen/research.py` preserves the committed source for auditing the injection lock. Use the corrected top-level script for development totals. Recomputing all 3,168 cases gave identical individual records.

The prospective trial requires fresh hosts, 90% usable coverage per real group, an exact paired superiority test on confirmed planets, no injection losses in aggregate and no increase in any negative group. The power calculation uses an illustrative 5% gain and 1% loss and concerns the primary test only. The current catalogue fails enrollment. A different mission requires its own frozen validation design.

## Sources and credit

The approach draws on [Robnik et al. on Bayes factors and multiple candidates](https://doi.org/10.1093/mnras/stag419) and [Robnik & Seljak on null-signal templates](https://arxiv.org/abs/2509.07409). This implementation uses different filters and priors. No direct performance comparison to either paper was made. Credit NASA, the Kepler team, [MAST](https://archive.stsci.edu/kepler/) and the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). The MIT licence covers the benchmark code and documentation. Third-party data and dependencies have separate terms.
