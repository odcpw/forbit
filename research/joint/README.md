# When should a second telescope change our mind?

**18 December 2026. Keep both methods in research.** The new period
selector missed ten more correct selections on a fresh simulation at
fixed capacity. The visit selector is worth testing separately. It
found better coverage on previously examined stars, with a much smaller
difference in expected sensitivity. Neither result demonstrates a new
astronomical source.

## The blind comparison

We committed a [challenge](Challenge.md) separately from the
[detectors](Methods.md), drew a fresh random seed and recorded its hash.
The arms used the same set of proposed periods. One saw a simulated
Kepler-like series, the other also saw a TESS-like series. Both could
leave a slot empty. We committed the paired forecasts before revealing
the labels. Two machines independently generated identical prediction
bytes and scores. Both machines checked the same trial.

| Outcome | First instrument | Both instruments |
|---|---:|---:|
| Synthetic hosts | 2,048 | 2,048 |
| Review slots | 512 | 512 |
| Correct period on the correct kind of source | 235 | 225 |
| Control sent to review | 162 | 147 |
| Wrong period on a target | 11 | 4 |
| Slot unused | 104 | 136 |

In the [paired result](simulation.json), ten slots changed in favour of
the combined method and twenty against it. The one-sided exact probability
for improvement was 0.979. We required at least 16 net gains and a
one-sided probability at most 0.025, alongside false-review checks. The
observed losses do not establish that two instruments are inherently worse.

[After opening the labels](losses.json), we found that 18 of the 20 losses
involved abstaining on a host where the single-instrument method was
correct. In each of those 18 the joint fit at the original proposal had
a nonpositive score after the search penalty. In two slots another
source displaced a correct choice. Do not adjust the thresholds and
count this draw as a new test. A worthwhile next experiment would ask
whether an additional instrument can be reserved for discriminating
between competing clocks when the expected sensitivity is sufficient.

The trial tests how well each method ranks supplied periods. It leaves the initial period search untested.
The two methods are research comparators. The live production pipeline
continues unchanged. A real blind comparison needs adequately many
unexamined, independently separated sources, realistic controls and a
future measurement that distinguishes the predictions. The selected
archive below is ineligible. The [remaining Kepler pool](../synthesis/Methods.md#how-many-kepler-positions-are-left)
is already small before requiring a second instrument. The metadata
preflight found at most 55 isolated matches in the screened TESS
two-minute product lists for sectors 1–96, 42 with multiple visits,
before checking data quality. This is a provisional planning estimate
for those lists and exclusions only. It says nothing about full-frame
coverage. We opened no fresh light curves for this comparison.

## What we could combine

The [overlap census](Overlap.md) found 942 previously studied Kepler
positions with usable target-specific TESS extractions. Only 250 had
at least two distinct historical cycles measured under the existing
predictions. Positions can share a detector footprint. The 408 future
predictions had no eligible post-registration observations at the census.

The [private store](store.py) checks the original report, identity,
source digest, stitched prefix and sector quality before keeping
normalized time, flux, uncertainty and segment with provenance. It
retains 51,408,277 Kepler and 49,188,751 TESS measurements. Simultaneous
extractions of the same pixels do not become independent observations.
The [second importer](fading_store.py) retained 432 separately matched
Gaia and ASAS-SN pairs with 1,529,823 samples across three bands.
486 pairs lacked a compatible declared clock, 265 reports lacked a
pair, and seven failed the final measurement cuts. Those data have no
Kepler period bank and were excluded from the timing comparison.

The two SQLite files used 1.086 GiB combined at first ingest. A second
ingest rewrote zero records. Their limits are 3,072 and 128 MiB and they
also obey whole-archive admission. The Kepler roster is frozen to the
audited visit hashes. This is a research snapshot. It does not ingest
the entire sky. The [inventory](inventory.json) describes derived samples
after the source quality cuts. Full pixels and excluded samples cannot
be recovered from these reductions alone. Retain the originals.

## Choosing one observation

For 741 eligible historical positions the selector chose one TESS sector
under each star's earliest-visit byte budget. It changed 223 decisions.
The [sealed selections](seals.sha256) were replayed against actual
sampling and noise. [Re-extracting all 741 original ZIPs](retrieval.json)
reproduced all 1,251,628 selected time, flux and uncertainty triples.
The byte counts refer to archived products. No paid transfers occurred.

| Retrospective measure | Earliest | Selected | Gained | Lost |
|---|---:|---:|---:|---:|
| Bytes of original products | 2,239,879,998 | 2,205,134,976 | | |
| Could sample a distinguishing difference | 560 | 622 | 63 | 1 |
| Nominal separation of at least three noise units | 47 | 50 | 6 | 3 |

The [paired counts](paired.json) measure opportunity under an assumed
depth and clock. They provide no evidence of actual dimming. The input
inventory already favoured good historical sectors. [Applying both
detectors](development.json) to the same selected archive gave 18
joint-only nominations and 51 first-only nominations, with 50 period
switches among shared nominations. The truth is unknown.

## Reproduce the checks

From this directory in the station Python environment (NumPy 2.5.5,
SciPy 1.18.1), run the following. The disclosed seed reproduces only
the retired synthetic trial. Real identifiers and forecast files stay
private.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -BI recount.py --simulate
```

On the station, supply the archive path as `$DATA` to check measurements.
The stored roster resolves the original audit even after the watch list
changes. A newly initialized database refuses a mismatched roster.
The full archive is required for re-extraction.

```sh
python -BI store.py verify "$DATA"
python -BI fading_store.py verify "$DATA"
j="$DATA/station/joint"
seal=$(awk '$2=="historical-visit-plan" {print $1}' seals.sha256)
python -BI visits.py retrieve "$j/measurements.sqlite" "$j/visits18" --sha256 "$seal"
python -BI visits.py replay "$j/measurements.sqlite" "$j/visits18" --sha256 "$seal" --workers 4
python -BI paired_visits.py "$j/measurements.sqlite" "$j/visits18"
```
