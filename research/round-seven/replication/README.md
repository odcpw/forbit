# Replicate the fixed-clock comparison on your own sample

The [original result](../../round-six/transit/README.md) concerned two measurements of a supplied clock. This kit reruns the comparison on independently selected CoRoT backgrounds. It uses the published generator, detector, power calculation and vote verifier in this checkout. No private fOrbit files, station, GPU or account are required.

## Offline demonstration

Use a complete checkout on Linux with the [round-four Python environment](../../round-four/README.md). The reference versions were Python 3.13.15, NumPy 2.5.5, SciPy 1.18.1 and Astropy 8.0.3. From this directory run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI kit.py demo
```

The demo uses 1,050 deterministic synthetic time series with slow variation, white noise and gaps. It creates 2,100 cases, scores them in another process, opens their roles, then regenerates everything and compares the inputs, decisions and result files byte for byte. Allow 1 GiB of temporary space. No network requests or telescope observations are involved. This checks the pipeline only. To check the published vote ledger instead, run `python -BI ../../round-six/transit/validate.py`.

## Choose the claim before acquisition

- **Same observing runs.** The default uses the original seven runs with a new local random salt. New selections can still overlap the unpublished original hosts. This supports a direct replication by a different operator. It cannot certify an untouched field.
- **Different observing runs.** On acquisition, add `--runs` followed by seven distinct, predeclared archive run codes. This excludes all 13 runs used by earlier CoRoT studies, including their catalogue IDs and sky envelopes. It requires matching NASA metadata and enough qualifying 512-second light curves in every proposed run. Availability of seven additional qualifying runs has not been established. Stop if coverage is insufficient.
- **Prior exposure.** Supply the IDs and coordinates of all hosts used or reserved by your team. Keep earlier calibrations and development data out. External review of prior use remains necessary in either mode. Hashes alone cannot prove complete disclosure or prevent an operator from trying many samples.

Predeclare your mode, history and [decision rule](../../round-six/transit/Protocol.md) before opening photometry. Publish unsuccessful attempts and held samples, including the reason for insufficient counts. No outcome here qualifies a detector for production or measures recovery of unknown periods.

## Make the challenge

On the custodian's machine choose a new directory outside the checkout, with several GiB free. The sample CSV illustrates the format with a fictitious entry. Use your actual prior records in decimal degrees.

```csv
corotid,ra,dec
9000000001,12.345,-8.25
```

```sh
umask 077
WORK="$HOME/corot-study"
mkdir -m 700 "$WORK"
cp /path/to/your/prior.csv "$WORK/prior.csv"
python -BI kit.py acquire "$WORK"
```

Only if your team has no prior exposures, omit the copy and add `--first-use` to the first acquisition. This writes a header-only ledger. The [collector](../../round-five/transit/collect.py) fetches public [NASA CoRoT](https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_CoRoT.html) data, freezes the order and tries 175 stars per run. Only acquisition uses the network. Resume interrupted downloads in the same directory with identical runs, omitting `--first-use`.

Retain the printed **Archive commitment** independently before generation. Use its 64 hexadecimal characters as `ARCHIVE`, and do likewise for the following **Input commitment** and **Decision commitment**. These commitments hash canonical records. The raw file digest differs when JSON indentation changes.

```sh
python -BI kit.py generate "$WORK" "$ARCHIVE"
```

The kit checks the catalogue, file hashes, IDs, sky separation, sampled triples and prior ledger offline. It requires more than 180 arcseconds between hosts, excludes positions within 360 arcseconds of earlier visits and rejects duplicate normalized flux series. The first 150 eligible hosts per run must pass the original sample size and power gate before injection. There is one fresh independent draw per host. Save the resulting **Input commitment** before scoring.

## Separate the roles

Give a separate scorer only a clean checkout, the input commitment and a private copy of `$WORK/anonymous`. Never give them the archive, private key, seeds or labels. Cases are copied in opaque tag order with uniform modification times. The scorer reads one case per vote. Shared samples could still reveal pairings to a malicious scorer. Use separate accounts or machines to enforce custody.

```sh
python -BI kit.py score "$WORK/anonymous" "$INPUT"
```

Have the scorer record the **Decision commitment** independently before unblinding. Return only `decisions.json` and `sealed.json` to the custodian's `anonymous` directory. Preserve the original directory and recorded commitments. On the custodian's machine run

```sh
python -BI kit.py open "$WORK/anonymous" "$DECISION"
python -BI kit.py replay "$WORK"
```

The complete sample and all seven leave-one-run-out subsets must each pass both tests. A missing case, altered role, changed file or insufficient enrollment blocks the analysis. Replay reuses the original seeds. Never count it as new evidence.

For independent checking, share only `lock.json`, `sealed.json`, `votes.tsv` and `result.json` from the anonymous directory, plus the retained decision commitment. The verifier uses the same checkout and needs no observations.

```sh
python -BI kit.py verify /path/to/shared-records "$DECISION"
```

Check `scope` in the lock before interpreting `mechanism_passed` in the result. The public verification checks the recorded votes and assignments. Confirming the original selection and measurements requires the private replay.
