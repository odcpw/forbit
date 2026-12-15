# fOrbit · When should a second signal count?

**Experiment release 03 · 15 December 2026.** We studied two kinds of confusion. A known eclipse can tilt a local fit and produce or conceal another dip. A moving source can fall outside the search region, or it can fall inside it and still be too faint to detect. We measured these effects separately. No new method met all its adoption criteria. These experiments make no claim of a new object.

| Question | Main finding | Evidence |
|---|---|---|
| Can a first signal bias the measurement of a second? | A five-point construction produces 2,440 ppm of false depth. Two Lean files establish the example and the cost of excluding uncertain samples under stated assumptions. | [Mathematics](math/README.md) |
| What escaped automated vetting? | 148 of 203 planted binary survivors have no possible secondary occultation. One allowed binary and one allowed planet injection produce identical flux at 1,028 samples. All six surviving inversions correspond to repeated brightenings. | [Control audit](controls/README.md) |
| Can orbital uncertainty improve an equal-size image search? | At 1,681 shifts per case the physical model recovered 167/450 catalogue trajectories against 157 and 140. It missed the CPU-yield and all-fields requirements. New trajectories were planted on previously studied ZTF backgrounds. | [Motion trial](motion/README.md) |
| Does the wider transit mask transfer to CoRoT? | All methods accepted 113/183 pairs under natural sampling. The engineered gaps made the intended stress comparison impossible. | [Frozen trial and decision](blind/README.md) |

## What the failed trial exposed

The first signal biased 341 ordinary event fits. On 3,429 matched events, the nominal mask left 36 biased while the wider mask left zero within a tolerance of 0.0001 ppm. The wider mask discarded 56 additional events and changed the fitted response to the second signal on 246 shared events. The [paired intervention](diagnostic/README.md) explains the tradeoff after unblinding. A [sampling experiment](native/README.md) also found substantial losses in the engineered pairs. Both diagnostics are for development.

For the moving-object search, 127 of the 150 faintest paths had a geometrically adequate unmasked template and insufficient image evidence. Improving detection at a known location deserves a direct comparison with enlarging the search area. A fresh image-field trial remains open.

## Reproduce the public evidence

From this directory, run the following with Python 3.10 or later. No dependency installation, network, credentials, GPU or access to an observatory is required for this first check.

```sh
python3 -I verify.py
python3 -I math/example.py | diff - math/example.json
```

The checker verifies the CoRoT hash chain, roster accounting and host-level results, the anonymous controls and the motion ledger. It reads the committed decisions. To recompute from light curves, use Linux x86-64 with Python 3.13.15 and the pinned software versions. Exact byte-level replay is sensitive to platform and version. The first network step downloads 192 public FITS files and a file list, about 257 MB, to a reusable cache.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 setuptools==80.10.2 batman-package==2.5.3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B blind/acquire.py
python -I verify.py --refit
python -I diagnostic/paired.py --check
python -B native/preflight.py | diff - native/summary.json
python -B controls/twin.py | diff - controls/twin.json
```

Set COROT_CACHE to choose the FITS cache. The refit creates a fresh temporary workspace. It reproduces the original seed, input arrays, decisions and summary without changing the published results. To rerun the moving-object study, see [retrieval and cached replay](motion/README.md#replay). For the formal results use [Lean 4.36.0](math/README.md#replay).

## Provenance and limits

The CoRoT public selection and code precede the anonymous decisions in Git history. After committing the decisions we opened the synthetic labels. All label sets in this directory are now spent. A second run measures reproducibility. The same machine controlled the sealing and scoring. No outside custodian verified the process.

The control histograms describe already inspected station measurements. They exclude private source registers. The control audit explains which operations require those records. All raw instrument products remain at the original archives. The released software and results are separate from the running observatory, the private dashboard and any specialist handoff. No public workflow sends observations or promotes a method automatically.

For a short introduction to the observational data, see [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/bulk_data_download/), [IRSA ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html) and [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/).
