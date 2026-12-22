# Unmatched moving alerts and the observing site

In the 22 December 2026 station snapshot, 12 ZTF triplets had returned
three empty SkyBoT proximity checks. Eleven agreed with a known numbered
asteroid to within one arcsecond at **each** recorded time when checked
from Palomar. The groups share observations. Together they represent 32
unique alerts and ten numbered hypotheses. No Rubin triplets qualified.

The first two examples were already known when this check was designed.
This retrospective diagnostic cannot measure discovery efficiency.
It never changes survey eligibility, certifies a new object or sends a
message. A matching position alone cannot prove a unique identification.

## What happened

In a repeat query for 63982 (2001 SR104), the SkyBoT endpoint returned
identical coordinates for observer codes 500 and I41. The archived
positions were 6.49–7.82 arcseconds away from the detections, beyond
the five-arcsecond minimum matching radius. For 4641 Ayako they were
5.04–5.74 arcseconds away. Using [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)
from the Palomar site, the largest offsets were 0.2895 and 0.2308
arcseconds respectively. The original cone results remain intact.

The [checker](../../station/ephemeris_check.py) examines linked triplets
with three complete, empty proximity checks. It verifies the detector
records and catalogue responses by SHA-256. It considers all numbered
asteroids in each stored cone, including those outside the proximity
cut. Exactly one common number is required for a JPL query. This misses
unnumbered objects, bodies outside a cone and ambiguous overlaps.
An empty result remains unresolved.

JPL receives the asteroid number, site and a list of epochs in UTC.
We check the returned target, Earth centre, exact observatory name
(I41 Palomar or X05 Simonyi), epochs, row count, units and ICRF coordinate
columns. We compare the three positions at the original unrounded broker
times by great-circle distance. Rubin midpoint times are converted from
TAI. All three offsets must be at most one arcsecond for the diagnostic
label `consistent`. A wrong site or missing row is a failed request.

## Why the timestamp matters

A [ZTF alert JD](https://zwickytransientfacility.github.io/ztf-avro-alert/schema.html)
marks the start of exposure. A fast object moves appreciably before
mid-exposure. We added an exploratory comparison after inspecting the
residuals. We request [Fink metadata](https://doc.ztf.fink-broker.org/services/search/objectid/)
for the three public ZTF identifiers. We require a unique exposure
matching the ID, time within 10⁻⁷ day and sky coordinates within 10⁻⁷
degree per axis. Add half its measured duration for the second calculation.
Missing metadata leaves that comparison blank. Both timing variants share
one JPL request. Only the original epochs determine the primary result.

Of 32 unique detections, 23 had unambiguous metadata in the per-triplet
queries. Each gave a 30-second duration and a nearest-object tag agreeing
with the numbered hypothesis. JPL offsets decreased on all 23, with
paired-sample medians of 0.276 arcseconds at the broker time and 0.111
at the midpoint. Those tags refer to the same observations.
[Per-detection offsets](offsets.csv) omit alert identifiers, timestamps
and coordinates. Rebuilding them requires the private snapshot.

The remaining triplet near asteroid 66008 gave 0.944, 1.082 and 0.925
arcseconds at the recorded epochs. Midpoints for the first two gave
0.151 and 0.290. The third had no matched duration. We retained the
unresolved status. There is no evidence here for a new asteroid.

## Replay

Run the offline regression from the repository root. The next two
commands need the station archive. The first previews eligible groups
without network traffic. The second requests fresh ephemerides.
Both open SQLite read-only. Current catalogue solutions, available
exposures and the eligible roster can change.

```sh
python -BI research/sky22/offline.py
db="$HOME/.local/share/forbit/station/index.db"
python -B station/ephemeris_check.py "$db" --limit 24
python -B station/ephemeris_check.py "$db" --limit 24 --request
```

On the deployed station, adding `--record` to the final command checks
the archive budget and stores only pending diagnostics. The alerts
service processes one group every five minutes. The checker serializes
queries from the same installation, stores compact predictions, offsets
and input digests in `fresh_ephemeris` and retries failures twice at
hourly intervals. The private `/api/fresh` endpoint returns up to 16
recent receipts in `ephemerides`.
