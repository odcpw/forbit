# Archiving a completed research reserve

[`archive.py`](archive.py) moves a **reviewed, finished study** off a Linux station in separate, operator-controlled steps. Use one exact reserve name at a time. There is no timer or automatic eviction. The source is always the station account's fOrbit `study-reserves` directory. The tool cannot select the live station database, rolling cache or raw archive.

Check whether any ongoing or planned replays still need the directory on the station. Keep the enrollment records and original observations separately. A station replay folder may contain only anonymized inputs and predictions. Archiving it neither reconstructs the original experiment nor creates another independent observation.

## Use

Run on the archival computer. Both machines need Python 3.11 or newer and rsync supporting `--fsync` and nanosecond timestamps. The station also needs `lsof` with `-Q` and visibility into all study processes. Use a previously verified SSH alias. Choose a private local directory on a different machine, outside the repository and any public share. The parent directory must already exist.

Set `HOST` to the SSH alias, `STORE` to the local destination and `ROUND` to the complete directory name from the finished job. From this directory in Bash, run

```bash
archive=(python3 -BI archive.py --host "$HOST" --store "$STORE")
"${archive[@]}" copy "$ROUND"
"${archive[@]}" verify "$ROUND"
```

When most of the files already exist locally, add `--basis "$EXISTING"` to the copy command. Use a trusted directory with the same relative layout as the named reserve. Rsync checks matching files and copies them locally without linking the archive to the originals. Missing and different files still come from the station. The same SHA-256 and metadata checks apply to the result.

Review the count of file paths, bytes across distinct inodes and SHA-256 digest. Inspect the private `$STORE/$ROUND.json` receipt. The archive preserves directory structure, regular files, internal hard links, mode bits and modification times. It does not preserve extended attributes or ACLs. The receipt includes private filenames. Retain an independent backup of irreplaceable material.

Stop here to keep the station copy. To release the station space, deliberately supply the reviewed digest as `DIGEST` and run

```bash
"${archive[@]}" retire "$ROUND" --sha256 "$DIGEST"
"${archive[@]}" verify "$ROUND"
```

The final verification is offline. Keep both the local directory and its receipt together. For later analysis, use a working copy of the archived directory so the originals remain verifiable.

## Checks and recovery

* Copy accepts an owned, private reserve with no writes to any recorded entry in the past six hours, as measured by modification times. The operator determines completion. A sleeping worker may still intend to return.
* The tool rejects symlinks, nonregular files, different devices, external hard links and incomplete directory scans. A directory lock serializes other invocations. The open-file check requires `lsof` to see the tool's own lock holder and no other process. Use this only on a trusted machine with quiescent studies.
* Copy compares source inventories before and after transfer with the local copy. Each inventory hashes regular file contents with SHA-256 and records the names, metadata and internal link relationships. A failed transfer may leave a private `.copy-*` staging directory. It never overwrites a named archive.
* Retirement rechecks local data, the supplied receipt digest and the station inventory. It moves the selected station directory aside, repeats the inventory and open-file check, then removes only verified paths. A completed operation leaves an `offloaded-<digest>.json` receipt on the station.
* If the connection drops, inspect the station before retrying. A `.retiring-<digest>` directory or `.pending-<digest>` receipt can mark an interrupted operation. Preserve these, verify the cold copy and reconcile the residual files with its manifest. Removal of thousands of individual files is not atomic.

The [station admission policy](../../../station/archive_space.py) reserves a margin below the archive limit and above its free-space floor. Archiving a completed study recovers only that study's bytes. Future downloads can exhaust the allowance again. The policy and the live workers are unchanged.
