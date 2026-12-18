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
