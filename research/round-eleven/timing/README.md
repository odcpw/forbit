# Can the timing fit predict a measured dip on another visit?

**16 December 2026.** On 179 new TESS stars, the early refit raised the number of five-minute matches from **21 to 39**, with 21 gains and three losses. The third sector provided a sufficiently precise event time on 77 stars. Eclipsing binary targets account for 55 of those events. The result supports further work on timing. It does not validate planet identification, a change to the live search or automatic scheduling.

[Protocol](Protocol.md) · [Forecast commitment](seal.json) · [Anonymous measurements](events.json) · [Counts](result.json)

## Held-out observations

A hit requires a period within 1% of the later sector's independently estimated period and a predicted center within five minutes of its measured dip. Every enrolled star remains in the denominator. All first, second and third visit files were retrieved. The 102 third visits without a qualifying timing measurement contribute zero hits to both methods.

| Catalogue group | Enrolled | Early refit available | Later center measured | Box hits | Refit hits | Gains | Losses |
|---|---:|---:|---:|---:|---:|---:|---:|
| Known or confirmed planet host | 50 | 15 | 10 | 1 | 7 | 6 | 0 |
| Planet candidate host | 67 | 26 | 12 | 3 | 9 | 7 | 1 |
| Eclipsing binary | 62 | 46 | 55 | 17 | 23 | 8 | 2 |
| **All stars** | **179** | **87** | **77** | **21** | **39** | **21** | **3** |

The box search produced a forecast for every star. For 92 it remained unchanged because fewer than three events contributed timings. On the same 65 stars where both early period estimates agreed with the later period, median absolute timing error fell from **10.14 to 2.45 minutes**. The measured events occurred a median 15.1 days after the last early bin.

The two-sided exact paired sign test gives $p=0.000277$ for 21 gains in 24 changed outcomes under independent fair signs. Stars sharing observing sectors could share systematic errors, limiting that interpretation. The three group comparisons are descriptive.

## Which event did we time?

After the comparison, we checked the later period against the catalogue periods for the same target and group. Of the 77 references, 37 agreed directly within 1%, 20 agreed only at half or double the catalogue period and 20 had neither match. Among the 37 direct agreements, the two methods scored 13 and 28 hits. Eight direct agreements occurred on known or confirmed planet hosts, where hits went from one to six. This small, retrospective check illustrates how often the independently selected dip and the listed period can disagree. It changes no original score. [Catalogue check](catalogue.py) · [Anonymous labels](catalogue.json)

## Independence and limitations

The [protocol and estimators](https://github.com/odcpw/forbit/commit/82d942e68045b9434c3c9876d916e64b1528f61e) preceded all forecasts. We committed the [early forecast digest and scoring code](https://github.com/odcpw/forbit/commit/cece973e6ee35e95f968e5e67f94e3056ad74e75) before requesting any third visits. No synthetic transits were used. The same research team held the observations and conducted the replay.

We used [MAST TESS SPOC products](https://archive.stsci.edu/missions-and-data/tess/data-products) and the [catalogues used in Round 10](../../round-ten/trial/Later.md). The available lists cover sectors 1–42, 47–56, 61–69 and 87–96. Selection used the [TOI disposition](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html) or eclipsing binary membership. Catalogue periods, durations and epochs were withheld. These catalogues can incorporate later observations, so selection enriches the sample for detectable variability.

Of 216 first-sector products, 37 were excluded by the sky mask. The 179 remaining targets span 45 different first sectors. A separate Astropy coordinate match found a minimum of 5.317 arcminutes between targets, 6.305 arcminutes from 436,042 earlier position entries and 24.977 arcminutes from 4,943 field entries. These are project exclusions and can include repeated coordinates.

For each star, the early model searches for only the strongest box between one and ten days. We compare the raw prediction with the [same event-time fit as Round 10](../../round-ten/seasons/README.md). The later search starts from scratch in a different sector on the same telescope. It chooses a window and fits its center on the two-minute data without consulting either forecast. We retain only a single qualifying event per star. Missing references can reflect coverage, timing precision, low depth, an unsupported period or no identifiable dip. They cannot establish that an event vanished.

The measured center and one-sector period are estimates, especially for asymmetric dips, aliases and stars with several signals. A formal error of two minutes or less assumes independent residuals and the selected trapezoid. It cannot exclude bias from stellar variability or a nearby contaminant. A timing match may track another signal in the aperture. This comparison uses one signal, a different proposal method and a different endpoint from the [two-injection test](../../round-ten/seasons/Transfer.md). Their success fractions are not directly comparable.

## Verification

From this directory, verify all anonymous rows offline with `python -BI study.py`. Each row gives the catalogue group, reference status and number of retained early events. Where measurable, it also contains the formal reference timing uncertainty in minutes and each forecast's absolute relative period error and absolute timing error in minutes. The verifier checks method hashes, sample sizes, fallback decisions and aggregate counts. Verifying the sealed forecasts themselves requires the private roster and observations.

For the original archive in `ROOT`, set single-threaded numerical libraries. The first command replays the FITS files. The next two create and replay a private data packet on a compatible machine without the catalogue IDs or FITS headers.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI study.py replay "$ROOT"
python -BI packet.py "$PACKET" --from-archive "$ROOT"
python -BI packet.py "$PACKET"
```

For a separate experiment, [visits.py](visits.py) records the selection from the private study layout. [study.py](study.py) separates `forecast`, `collect` and `measure`. Use a new study directory, protocol, sample and commitment for another test. Reusing the public forecast digest with different predictions is rejected.

Run `python -BI catalogue.py` to recount the post-disclosure period groups. Adding `"$ROOT"` checks the labels against the original catalogue snapshots in the private study layout.
