# Is there a repeat at the faint position?

**Four of five ZTF cycles dimmed at the main Kepler prediction.**
One Gaia measurement also dimmed in a sixth cycle. At the brighter
position, ASAS-SN sampled 11 cycles and the median change was close
to zero. The faint position deserves a check for blends, bad exposures
and accidental timing matches. There is no confirmed object or secure
source identification.

This is one selected system. The three instruments supplied **8,366
usable measurements** after matching and quality cuts. The raw counts
greatly overstate how often we saw the relevant events.

| Position and survey | Usable | Main samples / cycles | Secondary samples / cycles | Off-event scatter |
|---|---:|---:|---:|---:|
| Faint, ZTF | 2,848 | 11 / 5 | 22 / 10 | 4.32% |
| Faint, Gaia G | 89 | 1 / 1 | 0 / 0 | 1.20% |
| Bright, ASAS-SN | 5,337 | 40 / 11 | 50 / 16 | 1.06% |
| Bright, Gaia G | 92 | 1 / 1 | 0 / 0 | 0.08% |

Only the bright position has a matching Sky Patrol entry. ZTF
returned no rows for the bright position. The bright Gaia visit falls
in one of the 11 cycles already covered by ASAS-SN. Each row counts
one light measurement per exposure or Gaia field transit. Sampling
a cycle more than once does not add independent eclipses.

## How much does the timing matter?

Positive numbers mean dimming relative to the off-event baseline.
Each exposure contributes to one cycle median, then each occupied
cycle receives equal weight. The two columns can use different
observations. These medians are descriptive across filters and
cover only the sampled parts of the dips.

| Comparison | Kepler refit | Original search |
|---|---:|---:|
| Faint ZTF primary | 11.25% over 5 cycles | 3.53% over 5 |
| Faint ZTF secondary | 2.18% over 10 | 0.72% over 7 |
| Bright ASAS-SN primary | 0.02% over 11 | −0.36% over 8 |
| Bright ASAS-SN secondary | −0.08% over 16 | −0.04% over 16 |

The five ZTF primary depths at the refit were 11.73%, 11.25%,
−0.52%, 11.87% and 6.40%. Gaia G changed by 9.83% at the faint
position and −0.08% at the bright one. A single Gaia observation
cannot establish a repeat. **No faint primary exposure was in the
window for all forecast alternatives.** Six ZTF secondary exposures
in four cycles survived that check.

For scale, if the 4.52% Kepler depth carried over in full, dividing
by the ZTF scatter and multiplying by the square root of 11 samples
gives 3.47. Counting only five cycles gives 2.34. The corresponding
secondary estimates are 0.90 and 0.61. These are optimistic planning
ratios. The observed depths differ from the assumed ones. Neither
ratio is a significance test. Crowding, colour, missing detections,
calibration and correlated measurements all matter.

## Evidence and sources

The [design](https://github.com/odcpw/forbit/commit/3a64368) preceded
archive retrieval. We [froze membership and all predictions](https://github.com/odcpw/forbit/commit/db474f3)
before scoring and [sealed both replays](https://github.com/odcpw/forbit/commit/4aedb92)
before comparison. The [coverage file](sparse-lock.json) gives samples,
cycles and cycles with multiple samples in that order. The [measurements](sparse-results.json)
include individual cycle depths in parts per million. Direct phase
remainders reproduced the memberships and all 80 cycle summaries
across both clocks. These 80 include overlapping measurements.
Verify the published commitment here with
`python -BI sparse.py seal sparse-results.json | cmp - sparse-seal.json`.
Raw files, exact times and source identifiers remain private.

* [Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)
  epoch photometry from ESA DataLink. Convert the offset G transit
  times from barycentric TCB to TDB. Match each propagated DR3 source
  independently to its DR4 position.
* [IRSA ZTF light curves](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html)
  with zero catalogue flags. Use Palomar UTC times converted to
  barycentric TDB and off-event medians per object identifier.
* [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html),
  release `85548276addd484b`, serve ID `59a069d24cd114b7`.
  Shappee et al., Sky Patrol V3 in preparation,
  [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)
  and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
  Use detected quality-zero rows and medians per field, camera and band.
