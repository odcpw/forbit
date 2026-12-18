# Free TESS full-frame photometry

The [MIT Quick-Look Pipeline collection at MAST](https://archive.stsci.edu/hlsp/qlp)
offers per-sector target lists and public light curves extracted from
full-frame images. The station can check the target lists first, then
read selected light curves without retrieving entire images. This is
a magnitude-limited product. Most faint stars will need another approach.

The importer supports the first three historical releases (sectors 1–55).
It rejects later releases, including those with revised timing or
extraction conventions. See the [archive's timing notes, product
description and publication acknowledgements](https://archive.stsci.edu/hlsp/qlp).
The examples below use sector 14 in the Kepler field.

## Who enters this sample?

1. Start with positions searched by Kepler before the
   [overlap census](../joint/Overlap.md), where the watch list recorded
   sectors before that census and no measured samples. Exclude retained
   shortlist files, the other follow-up route, prediction targets,
   pending studies and the sealed test.
2. Check the target list against sky coordinates on the sphere. Require
   a unique TIC identifier in the list, separation within two arcseconds
   and no second listed position within 21 arcseconds on either side.
   These are static coordinate checks. They do not exclude an
   unresolved blend, recover high proper-motion mismatches, or prove
   the variability belongs to the target.
3. Count overlap with the 942 paired-study positions separately as
   possible alternate reductions. Never fetch them with this importer.
   A second reduction of the same TESS exposures cannot supply
   independent evidence.
4. For the new historical cohort, use the lowest indexed sector per
   position, recheck eligibility, then sort by a fixed hash of the KIC.
   Choose the first N positions before opening the FITS data. A missing
   or unsuitable product leaves a gap in that batch. There is no search
   for a more favourable sector or replacement star. The limit specifies
   a prefix of the currently eligible list, so repeating the same command
   on unchanged inputs skips already stored measurements.

## Run on a station

From the installation directory with the paired study and its
`station/joint/measurements.sqlite` roster in place, use the following.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
data="$HOME/.local/share/forbit"
.venv/bin/python -BI research/selective/frames.py inventory "$data" --sectors 14
.venv/bin/python -BI research/selective/frames.py ingest "$data" --limit 16
.venv/bin/python -BI research/selective/frames.py verify "$data"
```

Inventory accepts up to three comma-separated sectors per invocation.
For each new sector it downloads a public [target list](https://archive.stsci.edu/hlsps/qlp/target_lists/s0014.csv)
into memory. A cached list entry contains the source URL, SHA-256 and
matches. It avoids future list transfers for that sector. Ingest
considers **all** indexed sectors and retrieves at most 128 products
per invocation, one request at a time. The FITS body limit is 2 MiB.
The whole-archive bulk admission check runs before transfers and writes.
The private `station/joint/qlp.sqlite` file has a 128 MiB page limit.
SQLite journaling and temporary transfers require additional headroom.
Verification is offline and emits aggregate counts.

## Measurement contract

The importer checks the QLP origin, TIC, sector, coordinates, time
reference and FITS checksums where present. It accepts barycentric TDB
days referenced to JD 2457000 and adds 2167 days for the shared
Kepler reference of JD 2454833. It requires 80 or more good samples,
zero quality flags, finite positive KSPSAP flux and error, monotonically
increasing times and distinct cadence numbers. Flux and error are scaled
by the good-sample median, with unity subtracted from flux. Sector,
camera, detector, filter rules, error values, original candidate periods,
source identities, byte counts and hashes are preserved.

Read the database with `research/joint/store.py` via `records(path)`.
Each row supplies one TESS timeline and a Kepler period bank. The
original Kepler measurements are absent from this file. It is a
standalone development source, outside the original 942-position
comparison. Never append another TESS series without checking exposure
overlap. Future use of these positions must account for this access.
The hashes allow a later source check. They do not guarantee that the
archive will continue serving identical bytes. This importer does not
run detection, change live rankings or promote targets.

## Pairing and replay on the original station

The pilot has two fixed batches. For QLP we paired the first 16 stored
curves with the original Kepler measurements. [pair.py](pair.py) requires
the exact SHA-256 and length of the original screen's FITS prefix, the
original period bank, the correct KEPLERID and valid FITS checksums.
It reuses the station extractor and stores compressed measurements in
a separate 48 MiB database. It does not reconstruct the discarded
individual quarters or retain another raw copy.

For [TESSCut](pixels.py), the one-time command
`pixels.py plan "$data"` made a private manifest. The pilot used a
hash ordering of nonurgent historical Kepler screens, required retained
Kepler files and listed sectors in both observing intervals, and kept
the planned positions at least about six arcminutes apart. Each cutout
uses the station's simultaneous target and neighbour model. We accept
the time reference in the FITS header. No extra correction to the
individual star's sky position is inferred. Both the compressed ZIP
and its digest are kept, with a 256 MiB database cap and a 512 MiB
transfer budget. Each failed or interrupted attempt costs the maximum
24 MiB in that budget. A retry skips completed cutouts.

The commands below assume the original manifest and completed QLP
ingest. The fetch and pairing steps can access the public archives.
The other commands read the retained inputs. Replaying a stored
review requires byte-for-byte identical output. The replay refuses
an incomplete acquisition or a newly reserved pilot target. Keep
separate batches for later projects. The station's changing eligibility
and archive contents may preclude exact reconstruction on another host.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
data="$HOME/.local/share/forbit"
r=research/selective
seal=$(awk '$2 == "pixel-roster" {print $1}' "$r/seals.sha256")
.venv/bin/python -BI "$r/pixels.py" fetch "$data" --seal "$seal"
.venv/bin/python -BI "$r/pixels.py" verify "$data" --seal "$seal"
.venv/bin/python -BI "$r/pair.py" "$data"
.venv/bin/python -BI "$r/neighbours.py" "$data"
for cohort in historical cutouts qlp
do
    .venv/bin/python -BI "$r/review.py" "$cohort" "$data" --workers 3
done
```

The three new main database caps sum to 432 MiB. Journals, small
reports and the previously built paired archive are additional. The
station defers bulk intake above 214 GiB to leave space for live work
under the 220 GiB ceiling. The pilot runs on demand and does not
schedule more downloads. The [pilot results](pilot.json) include
aggregate counts and hashes. Stored QLP verification checks the
reduced arrays, their metadata and digests. It cannot independently
repeat the reduction without retrieving the original FITS again.
