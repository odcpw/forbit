# Which observations can we actually combine?

At 20:04 UTC on 18 December 2026, **942** of **146,771** searched Kepler positions had a usable, target-specific TESS extraction in the watch archive. The [snapshot](overlap.json) counts one current watch report per KIC. It records a hash of the sorted report digests to identify this development set without listing targets.

| Mutually exclusive watch coverage | Searched positions |
|---|---:|
| No visit record | 139,364 |
| Listed sectors without measured samples | 6,150 |
| Samples, but no unflagged target fit | 315 |
| One usable sector | 52 |
| Multiple usable sectors spanning less than 365 days | 13 |
| Multiple usable sectors spanning at least 365 days | 877 |

The span uses sector start times. A usable sector has samples, a positive target noise estimate, finite dates, and no unresolved-neighbour flag. This does not rule out contamination. Single-sector follow-up uses a different run ID. Joining the exact Kepler name adds two aperture-only positions to the 1,257 with any watch samples. Counting a second extraction of the same images twice would inflate coverage.

Among the 942, existing timing fits supplied at least one measured target window on 275 positions and at least two distinct predicted cycles on 250. Other positions can still inform development. Sensitivity depends on depth, timing and blending. Among all 408 positions with registered predictions, zero had a qualifying recorded future event. This is missing evidence.

Other groups must remain separate.

* The fading archive contains 925 Gaia DR4 and ASAS-SN pairs after the station's identity checks. Of these, 890 distinct Gaia sources have at least 15 nights in each and overlapping date ranges. The dates need not coincide. The infrared archive contains 503 Gaia counterparts with three or more WISE months. These two sets share no exact DR4 ID.
* The colour survey linked 46,364 of 150,990 open field entries across catalogues. Objects can recur across fields. Only 248 of 98,086 rolling dated rows contain a measurement with positive error, including four with both SPHEREx and WISE. Many entries are spectroscopy dates. The 14,515 distinct Gaia DR3 aliases have no exact match to searched Kepler positions. This comparison uses only the dated history.
* The context cache contained 18 ZTF/Rubin proximity pairs. No retained ZTF or Rubin object or K2 finding in that cache lay within two arcseconds of a searched Kepler position. This static angular check ignores proper motion and covers only the rolling sample. It cannot establish an identity, exclude a moving source, or describe full archive coverage.

Run `python research/joint/overlap.py /path/to/forbit-data` with the station environment. The [audit](overlap.py) opens each database read-only in its own snapshot, verifies the watch and lab report hashes it reads, and prints counts only. Snapshots may differ by seconds and change as surveys rotate. It reads no closed colour-study outcomes and does not score any targets. Availability is neither a fresh blind sample nor a discovery.
