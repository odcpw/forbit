# 17 · When the audit reports zero uncertainty and misses

**Reject the sampled normal intervals for rare outcomes.** Keep a complete
count of rare routed cases and their unresolved follow-ups. At the specified
sampling rate the mean estimate was close to the census, yet the intervals
failed badly. Nothing here measures a planet false-alarm rate.

[18 December follow-up](Window.md#what-reached-review-on-18-december) · The next 4,393 searches led to one incomplete internal review. Two controls were still pending.

## What the station recorded

The [design](Protocol.md) was published in `72b9dce`. One read-only
transaction at 08:35:42 UTC on 16 December 2026 captured 99,712 latest
Kepler screens created before 08:33 UTC. [The extractor](census.py)
verified each screen digest, then traced the CPU report by its exact
parent screen, both follow-up records by CPU run and any lab decision by
that same run. The public [cell totals](cells.json) omit identifiers
and coordinates. An independent reader can repeat the sampling and
arithmetic. The original private ledger is required to verify each link.

* 3,565 screens lacked a fit. 96,147 searched, including 21 older records
  without a separate primary result. There were 95,918 recorded masked
  retries. The masked period was selected on 56, with 54 queued for CPU
  confirmation. On the other two it did not advance.
* 95,575 extended searches had 222 results free of extended flags. They
  overlap the other branches. They are neither 222 extra stars nor
  independent repetitions of a signal.
* The CPU queue contained 227 science cases and 989 randomly selected
  screen negatives. Keep the latter separate from the new cell draws.

| Queue and selected fit | Queued | CPU linked | Pending | Unlinked | CPU review | Pixel measured | TESS measured | Both |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Science, direct | 173 | 171 | 2 | 0 | 77 | 75 | 67 | 65 |
| Science, masked | 54 | 52 | 1 | 1 | 7 | 3 | 7 | 3 |
| Negative control | 989 | 980 | 9 | 0 | 1 | 1 | 1 | 1 |
| Total | 1,216 | 1,203 | 12 | 1 | 85 | 83 | 71 | 69 |

The one unlinked row had an empty candidate run file. Of 1,203 linked
CPU reports, 1,028 screened out, 90 overlapped a catalogue and 85 reached
review. All 85 had a statistics record, both follow-up records and a
linked incomplete lab assessment with blockers and transmission disabled.
There were zero Kepler manual decision log entries. The primary pixel
summary must cover the position with at least one event and an offset.
A TESS measurement requires at least one event, a depth and positive
uncertainty. Neither condition establishes physical association. One
control reaching review warrants tracing negative selections, without
assigning it a physical label. Direct and masked stars differ at selection.

## Can a smaller audit recover those counts?

An audit samples **whole sky cells within each stratum**. Cells in
different strata use independent draws. The first draw included 27,382
screens, with all CPU queues and extreme primary scores included by design.
The table uses the next 1,000 random draws and the [fixed procedure](sample.py).
The check region is defined by declination, with no claim of independent
detectors. Coverage is the fraction of intervals containing the known total.

| Region | Recorded outcome | Census | First weighted estimate | Mean error across repeats | 95% interval coverage |
|---|---|---:|---:|---:|---:|
| Check | Masked retries | 30,121 | 29,951.5 | −10.26 | 93.4% |
| Check | Extended searches | 30,028 | 29,850.8 | −9.44 | 93.5% |
| Check | Clear extended fits | 75 | 82.7 | +0.20 | **21.0%** |
| Other | Masked retries | 65,797 | 68,106.3 | −37.51 | 94.7% |
| Other | Extended searches | 65,547 | 67,831.6 | −35.98 | 94.9% |
| Other | Clear extended fits | 147 | 143.0 | +0.35 | **36.7%** |

The planned 93% minimum in the check region failed. On 790 draws there
the estimated standard error for clear fits was zero and the total was
wrong. A close mean and a successful first draw would have concealed it.

**Exact explanation after seeing the failure.** The certainty component
already contained 73 of 75 clear fits in the check region. The two left
were in two different strata, each with exactly one positive cell. A draw
misses both with probability

    (1 − 30/298) × (1 − 26/253) = 0.80691.

Every such miss returns 73 with a zero-width interval. Thus even with
arbitrarily many repeats the frozen interval procedure could cover at most
19.31% of the time in this region. Observed coverage in a finite simulation
can exceed that population limit. [Exact enumeration by stratum](absence.py)
uses C(N−K,n)/C(N,n) for avoiding K positive cells when drawing n of N
without replacement. The other region has four residual clear outcomes and
a 65.34% chance of missing all of them. This calculation uses the full census.
It cannot estimate unseen positives when the census is unavailable.

## Replay and boundary

From this directory in the published repo, using Python 3.11 or newer

```sh
python -BI sample.py | diff -u estimates.json -
python -BI absence.py
```

An operator can run `python -BI /path/to/census.py` from a private station
snapshot with sibling `runs` and local evidence directories. The extractor
requires SQLite JSON functions. A later database may have replaced screens
and completed follow-ups. The frozen cell file fixes this comparison.

This is a finite workload result. A new design needs a new check before
scaling. The retained table overwrites prior screens, so even valid links
cannot reconstruct all historic retries or every rejected period. A
[separate trial](../../round-three/controls/README.md) also showed that
many planted binary survivors lack a secondary eclipse. Measuring wrong
physical attribution still needs independent labels, source-level
injections through pixel review, preserved retries and dispositions,
and new fields. GPU peak tails alone cannot supply them.
