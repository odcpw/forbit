# 17 · Follow the queue through the next observation window

The [previous census](README.md) ended at 08:33 UTC on 16 December
2026. Use the [same linkage rules](census.py) on the retained Kepler
screens from then to 09:19 UTC on 18 December. Recheck that frame
later and separately follow arrivals from 09:19 through just before
14:45 UTC. Record the actual snapshot times. This leaves a short
interval for confirmation jobs to finish before the end of the
six-hour study. Keep pending and unlinked jobs visible.

The start of this work and the previous census define the first window.
Its overall size and queue count were inspected before recording this
plan. This is an operational census. Neither window tests a new method.
If a historical screen has been replaced, report the changed frame
and avoid interpreting the difference as follow-up alone. One latest
screen per Kepler identifier does not imply distinct astrophysical
sources. Keep science and negative-control paths separate. Measurement
availability does not imply corroboration.

Run [window.py](window.py) in the station data directory, once without
arguments, then with the path of the initial JSON after 14:45 UTC.
Only the aggregate results leave the station. No settings, queue entries,
or follow-up decisions change.

## What reached review on 18 December?

**One of 17 science cases reached internal review.** It had a pixel
measurement and a TESS measurement. Its assessment was incomplete,
with blockers recorded and transmission disabled. Sixteen other
science cases overlapped existing catalogue entries.

The [frozen plan](https://github.com/odcpw/forbit/commit/427e87d)
specified a 326-minute processing window from 09:19 to 14:45 UTC.
At the [15:08:24 snapshot](final.json), the station retained 5,286
Kepler screens from that window. Of these, 4,393 ran a period search
and 893 had no fit. The searched rate was about 809 per hour. These
are processing times for archived data.

| Path | Queued | CPU linked | Pending | Unlinked | Screened out | Catalogue overlap | Internal review |
|---|---:|---:|---:|---:|---:|---:|---:|
| Science, direct | 16 | 16 | 0 | 0 | 0 | 15 | 1 |
| Science, masked | 1 | 1 | 0 | 0 | 0 | 1 | 0 |
| Negative control | 40 | 38 | 2 | 0 | 37 | 1 | 0 |
| Total | 57 | 55 | 2 | 0 | 37 | 17 | 1 |

Neither pending control counts as a rejection. The controls were
sampled from the screening pipeline and lack independent truth labels.
The 21 extended fits without flags overlap the other paths. They
cannot be added to the queue as extra objects. Measurement availability
alone does not establish a repeat or identify a source.

### Did the previous records change?

The [09:49:31 snapshot](initial.json) contained 48,145 screens for the
earlier interval from 16 December at 08:33 UTC to 18 December at 09:19.
Both snapshots matched its screen digest and the older 99,712-screen
frame. Both counted 41,610 searches, 69 science cases, 451 controls,
520 linked CPU reports and 20 reviews, all incomplete. Fifteen reviews
had both measurements. The digest of linked evidence **changed** even
though all path counts agreed. The lab refreshes records. The digest
alone cannot identify the changed files or establish identical evidence.
No manual decision entries were linked to the reviewed records in
either interval.

### Operational follow-up

After the snapshot, the running confirmation, vetting, ZTF job and
watch workers reported a storage pause. The [archive guard](../../../station/archive_space.py)
reserves 1 GiB below the 220 GiB limit. At 15:10 UTC the measured
directory size was 219.3 GiB with about 162 GiB free on disk. Initial
screening continued. Treat the pipeline as partially paused until the
archive has room and the pending checks complete. The audit changed
no budgets, records or services.
