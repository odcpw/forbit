# fOrbit colour study, version 2

This is a research preview. The synthetic benchmark checks the software. The prospective comparison has no published result. The preceding pilot ended with eight training fields, no calibration or test fields and no promotion.

## Run the benchmark

Unpack the methods kit in a new directory. Use Python 3.13 and the provided CPU package pins.

```sh
sha256sum -c SHA256SUMS
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python colour_benchmark.py
```

In the source repository, use the same dependencies and run `PYTHONPATH=station OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python station/colour_benchmark.py`. The benchmark uses no network, station state, GPU or survey data. Its fixed seed generates 248 artificial fields with simple power-law continua. It exercises the comparison on 10,240 test rows. These spectra omit many real astrophysical correlations. The benchmark cannot establish survey performance or approve the method.

## Prospective protocol

The unit of allocation is a main-survey DESI DR1 HEALPix field. A new field must start after the lock, have an ID above the cutoff, contain at least 64 usable objects and lie at least 3.2° from earlier field centres. The input aperture is 1.5°. One fifth of tags by hash remain exploratory. Historical fields cannot enter any phase. The collector alternates bright and dark programmes and keeps unrelated catalogue searches running. Protocol, selection, software, dependencies and original FITS digests are checked on replay. The DESI sampling functions have a separate fingerprint so changes to an unrelated archive parser cannot silently change admission.

| Phase | Fields | Objects per field | Purpose |
|---|---:|---:|---|
| Fit | 40 | 64–512 | Reference distributions |
| Calibration | 48 | 64–512 | Fixed thresholds by programme and spectroscopic class |
| Test | 160 | 64 | One final paired evaluation |

Each phase contains equal numbers of bright and dark fields. A source ID hash defines order. Duplicate test or training identities, substituted inputs and overlapping trial fields invalidate replay. No calibration or test object can enter the open peer bank, history, field browser or per-object downloads. Nearby later fields stay buffered. Aggregate progress is visible. The closed-study download becomes available only after the final computation. The station owner can access the underlying databases, so this is procedural blinding at the application boundary.

## Measurements and scores

The [DESI data model](https://desidatamodel.readthedocs.io/en/latest/column_descriptions.html) supplies photometry and inverse variances. Require clean spectroscopic solutions, Δχ² ≥25, unmasked g, r, z, W1 and W2 with S/N ≥5 in each band and E(B−V) ≤0.15. This excludes faint and highly reddened objects. Apply [extinction coefficients](https://www.legacysurvey.org/dr10/catalogs/) to extragalactic objects only. Stellar comparisons use observed colours.

1. The first comparator uses a median and scaled median absolute deviation by class, photometric system and stellar subtype or redshift bin. Sparse bins fall back to the class.
2. The second uses the earlier matched, diagonal residual score. Neighbours depend on brightness, subtype or redshift, extinction, image system and morphology. Require at least 32 peers across three fields, up to 64 peers.
3. The new score uses the same neighbourhood. Clip residuals at three robust scales, subtract average measurement covariance, project onto positive eigenvalues with a 0.04 mag floor and shrink 20% toward a diagonal. Add the target covariance and compute Mahalanobis distance. Adjacent colours share one band with opposite signs. For the first-difference matrix D the noise term is D diag(σ²) Dᵀ. This approximates intrinsic scatter and assumes independent flux errors. The most unusual conditional residual helps explain a score.

For each method, programme and class, use the order statistic at ceil(0.99 × (n+1)) of finite calibration scores, with at least 100 observations. Use strict exceedance. No supported threshold means abstention. Spatial correlations and population shifts preclude a survey-wide false-alarm guarantee.

Inject one component into each held-out measurement. The four equally allocated families are warm dust (500–1,400 K), a hot component (8,000–30,000 K), a redshifted emission line and a rising power law. Use 0.2, 0.4, 0.7 or 1.0 mag brightening in the template peak band. These band-centre simulations approximate line transmission and photon noise. Add independent variance proportional to extra flux divided by original flux, update inverse variances and select peers again. They do not simulate detector pixels, blending, selection into spectroscopy or exact filter responses.

## Decision and reproduction

Count only new triggers. Abstentions count as misses. Report the entire denominator, coverage, shared-support counts, unchanged triggers and rates by class, programme, family and amplitude. When the new method abstains, charge it the union of comparator alerts for that object. Also compare unchanged alerts on the intersection of supported objects.

Require at least 95% coverage, a recovery gain of at least three percentage points over both comparators, higher paired yield, and a one-sided paired field sign test with p ≤0.005 against each comparator. Require no increase in unchanged alerts in either comparison, a positive one-sided 95th percentile ≤2% from 10,000 programme-stratified whole-field resamples of charged alerts, and no subgroup loss above five percentage points with at least 100 objects per group. Unchanged alerts can include real anomalies. These gates only allow human review of the five-band method. Cross-survey flags, light curves and infrared templates are exploratory. No outreach or promotion is automated.

After closure, use the separate closed-study kit and verify its checksums. Run `python colour_model.py` in the unpacked directory to extract the original FITS, repeat the full calculation and check the result digest. Report failed gates and negative results alongside successful ones. Never tune on this cohort and call it fresh again.
