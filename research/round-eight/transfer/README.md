# Can guarding a second transit measurement help on TESS?

**15 December 2026 · internal cross-survey replication.** The guarded measurement passed its fixed-clock test on new TESS backgrounds. It recovered **572 of 1,050 planted pairs** against 464 for the separated measurement. The gain was 108 pairs, or 10.29 percentage points. Both methods accepted zero matched primary-only scenes. The full comparison and all seven sector omissions passed both registered requirements. Both methods received estimates of the orbital periods in advance. No detector or candidate was promoted.

[Protocol](Protocol.md) · [Registration](https://github.com/odcpw/forbit/commit/47ee975) · [Committed cases](https://github.com/odcpw/forbit/commit/b5f7fdc) · [Sealed predictions](https://github.com/odcpw/forbit/commit/d65947a) · [Paired ledger](votes.tsv) · [Full result](result.json)

## What changed across telescopes

The [CoRoT measurement study](../../round-six/transit/README.md) supplied approximate periods, epochs and widths to both methods. Both kept secondary events well separated from the primary. The guarded measurement also removed samples close to the primary before estimating the local baseline and noise. That distinction can matter when a primary eclipse overlaps the region used for the local fit. Both methods had to accept the planted pair and reject the matched primary-only scene to count a recovery.

We repeated this design using [TESS SPOC photometry](https://archive.stsci.edu/tess/bulk_downloads.html) from seven southern sectors. Binning 13 adjacent two-minute samples gives 1,560 seconds versus 1,536 in the earlier study. The observing spans are much shorter. Both the simulator and measurements use the new exposure duration. Their widths and timing errors therefore scale by 1.015625. We retained the original distributions of orbital periods and amplitudes and kept the same decision thresholds.

All 1,316 selected products arrived. We checked each padded header and data unit directly using the [FITS checksum convention](https://fits.gsfc.nasa.gov/registry/checksum/checksum.pdf). Four light curves lacked adequate sampling. We excluded 81 by sky region, 15 for prior use or proximity to earlier observations and 18 for duplicate IDs or close neighbors. Another 148 were surplus. The first 150 eligible stars from each sector entered. An independent calculation using cadence-number groups and Astropy sky matching reproduced the roster digest. The closest pair was 269 arcseconds apart. Minimum distances to positions and motion centers in the exclusion record were 384 and 3,945 arcseconds respectively.

| TESS sector | Hosts | Separated | Guarded | Gains | Losses | Guarded singles | Guarded coverage ceiling |
|---|---:|---:|---:|---:|---:|---:|---:|
| S001 | 150 | 83 | 101 | 19 | 1 | 0 | 111 |
| S002 | 150 | 87 | 102 | 17 | 2 | 0 | 113 |
| S005 | 150 | 70 | 84 | 16 | 2 | 0 | 93 |
| S007 | 150 | 64 | 76 | 13 | 1 | 0 | 98 |
| S009 | 150 | 58 | 71 | 14 | 1 | 0 | 83 |
| S011 | 150 | 32 | 47 | 16 | 1 | 0 | 51 |
| S013 | 150 | 70 | 91 | 22 | 1 | 0 | 97 |
| **All** | 1050 | 464 | 572 | 117 | 9 | 0 | 646 |

The registered upper bounds under the gain and single-acceptance null hypotheses were 1.28 × 10⁻¹⁸ and 6.13 × 10⁻¹⁰ for the full comparison. Both were below 0.025 after every sector omission. These conditional bounds concern independent simulation draws on the fixed backgrounds. They do not measure the probability of finding a planet. The sector rows are descriptive, and the final column is an additional coverage diagnostic.

## What coverage alone allows

The [post-reveal diagnostic](support.py) uses the observed timestamps and supplied clocks with zero flux. For each primary and secondary measurement, the nominal phase needs three usable events spanning both halves of the series. At least 12 of the 15 comparison phases must also meet this requirement. We checked that no vote exceeded these geometric limits.

The [coverage ledger](support.json) gives a median observing span of 25.30 days. Of the 1,050 guarded cases, one lacked primary support, 208 more lacked support at the second clock and another 195 lacked sufficient comparison phases. **404 cases could never pass, regardless of signal strength.** Among the remaining 646 cases the fit recovered 572. This conditional count does not replace the preregistered denominator. The separated fit had a slightly higher ceiling of 658.

The next useful experiment is to extend the observing baseline across sectors. Keep non-observations explicit and measure whether additional visits restore both second-clock and comparison-phase coverage. This requires fresh data and a new registration.

Each method uses approximate clocks supplied by the simulator. It does not search for the two periods. For a separate test with unknown periods, see the [blind K2 search](../../round-seven/transit/README.md). This study uses real backgrounds, planted transits and one project's own custody chain. It supplies no direct estimate of astronomical precision, no externally independent replication and no production approval.

## Verification

Use the [scientific Python environment](../../round-four/README.md) from a complete checkout. From this directory the following offline command checks method hashes, sector membership, anonymous votes, paired assignments, the full decision and all seven omissions.

```sh
python -BI experiment.py verify
```

Separate runs locally and on the observatory host agreed on all 2,100 decisions. We regenerated the exact inputs, ledgers, coverage diagnostic and outcomes locally and checked the decision thresholds independently with integer arithmetic.

The first bit in each vote belongs to the separated measurement and the second to the guarded measurement. The [input](lock.json) and [decision](sealed.json) commitments preceded scoring and opening respectively. A scorer seeking to infer pairings could still exploit shared samples. Independent observers should keep the scoring environment separate. Prior observation history, individual host identities, telescope files and private keys stay with the custodian.

To replay the original experiment, the custodian sets `WORK` to the private reserve holding the original lists, salt, frozen roster, mask, station history, product receipts, FITS files and secret draws. The following command creates a temporary copy of all inputs and checks byte-for-byte agreement of the lock, seal, ledger and result. This requires no network, GPU or new random draws.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI experiment.py replay "$WORK"
```

The coverage check uses the original anonymous case directory and the published votes. It reads only timestamps and supplied clocks from each pair after verifying the input file hash.

```sh
python -BI support.py "$WORK/anonymous" | cmp - support.json
# Without a retained anonymous directory, reuse the original private draws.
python -BI support.py --rebuild "$WORK" | cmp - support.json
```

For provenance, [spoc.py](spoc.py) reads the MAST sector lists as text, commits the salted TIC order and fetches the corresponding public archive objects. [archive.py](archive.py) combines prior station snapshots, the histories of earlier experiments and this round's motion pointings. The original acquisition used `spoc.py "$WORK" --fetch` and `archive.py "$WORK" "$FIVE" "$SIX" "$SEVEN" "$MOTION"`. [experiment.py](experiment.py) checks the registered archive hashes. The custodian generated cases with `generate "$WORK"`, published `lock.json`, ran `score "$WORK/anonymous"` separately, published `sealed.json`, then used `open "$WORK/anonymous"`. The roster and mask hashes deliberately bind this run to a single dataset. A different sample needs a new public registration before injection. Never treat replays as additional observations.
