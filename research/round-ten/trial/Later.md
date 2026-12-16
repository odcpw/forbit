# Which control signals repeat in another TESS sector?

**Seventeen of 23 repeated. None distinguished the proposed period from all the alternatives tested.** Seven of the 17 also matched catalogue periods, including one known planet. The other ten need source identification. This is an exploratory follow-up on a selected sample. The [blind test](README.md) still failed.

[Selection diagnostic](diagnostics.json) · [Later-sector counts](continuation.json) · [Scoring code](continuation.py) · [Commit before obtaining the later flux](https://github.com/odcpw/forbit/commit/aba8393114ca58c3096cebdd24c6f1cb3a27e6b5)

## How the 23 were selected

After disclosure, we found 23 primary-only alerts among 25 stars that still required review. Each alert proposed one period within 0.1% of the planted primary. We kept the **other** period, epoch and duration fixed. We used the original TESS photometry without injected signals for the early fit and the later test. The same early flux had influenced selection, so its fit alone cannot validate a signal.

We committed the selection and test code before obtaining the 23 third visits from MAST. Each later sector follows the two search sectors and uses the same time origin. The [earlier predictive model](../../round-nine/forecast/README.md) compares the evidence after adding the later sector with the evidence using the early visits alone. A repeating dip must have positive fitted early depth and beat each of three alternatives by at least $\log 20$ in predictive log score. These alternatives are noise, a signal that disappears after the early data, and a smooth wave at the proposed frequency and its first harmonic. The score depends on the assumed noise and signal models. No calibrated probability of discovery follows from this threshold.

We also require at least two predicted windows with a dip. For duration $w$ and integration time $D$, the center must have at least one sample within $0.4w$ of the predicted time. Each side must contribute at least two samples between $w/2+D$ and $1.5w+2D$ from that time. The central mean flux must fall below the average of the two side means.

| Measurement on the 23 original targets | Stars |
|---|---:|
| Later sector retrieved, usable and covering at least two events | 23 |
| At least two positive dips | 22 |
| Beat noise | 19 |
| Beat disappearance | 19 |
| Passed all recurrence requirements | 17 |
| Also beat both alternative period models | 0 |

The rows for individual tests overlap. The last row additionally requires a margin of $\log 20$ over identical dips at half the period and over alternating depths on a cycle twice as long. The alternating model includes the original signal when the two depths are equal. Failure to separate the two does not establish a binary. It limits what we can say about the orbit.

## Catalogue check on 16 December 2026

We looked up all 23 targets by TESS Input Catalog identifier and compared the selected period $P$ with each positive published period $Q$. We counted a match when $|P/(kQ)-1|\le 0.001$ for $k$ equal to 0.5, 1 or 2. All matching hosts were among the 17 that repeated.

| Source | Rows examined | Direct | Half or double only |
|---|---:|---:|---:|
| [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html) `pscomppars` | 6,477 | 1 | 0 |
| [TESS Objects of Interest](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html) `toi` | 8,183 | 4 | 0 |
| [MAST TESS-EBs v1.0, sectors 1–26](https://archive.stsci.edu/hlsp/tess-ebs) | 4,584 | 5 | 1 |
| [Villanova TESS EB catalogue](https://tessebs.villanova.edu/search) confirmed export | 4,584 | 5 | 1 |
| Distinct hosts across sources | | 6 | 1 |

The two binary lists matched the same six targets. The TOI dispositions were one known planet, two false positives and one planet candidate. The planetary and binary records overlap the TOI list. We used `tic_id, pl_name, pl_orbper` from `pscomppars`, `tid, toi, pl_orbper, tfopwg_disp` from `toi` and `tess_id` or `tic__tess_id` with `period` from the binary catalogues. Live tables change.

**Ten recurring signals have no match in this check.** These catalogues do not cover every variable star or every sector. A matching identifier and period do not establish which star changed brightness in a crowded aperture. For all ten, check difference images, nearby sources, other variable-star catalogues and the literature before considering a physical interpretation. No target was submitted for external review.

## Replay

With the private enrollment, draws, original FITS files, predictions and later-visit receipts in `ROOT`, run from this directory

```sh
python -BI diagnose10.py "$ROOT/anonymous"
python -BI continuation.py "$ROOT"
```

The latter checks the original predictions and unmodified early control against their commitments, verifies the later file hashes and compares the aggregate results. The `--fetch` option is for the initial acquisition. Published counts and code allow inspection of the test. Reproducing it on the same stars requires the private roster and observations.
