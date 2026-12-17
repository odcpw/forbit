# What can real orbits tell us about the period choice?

The [separate commitment](references.json) covers 42 real hosts. The
[reference code](reference.py) assigned one period per host without using
a Kepler light curve. The scoring host receives only observation arrays,
alongside the main experiment. The operator compares the six refined
periods to the key after the forecast seal. A match means agreement in
period only. It says nothing about eclipse phase, source localization,
or a second companion.

| Group | Hosts | What the reference measures |
|---|---:|---|
| `gaia` | 7 | A fresh spectroscopic orbit that need not eclipse |
| `rv` | 11 | A previously screened transiting planet with a radial-velocity flag |
| `ttv` | 24 | A previously screened transiting planet with a timing-variation flag and no radial-velocity flag |

Keep the groups separate. The seven independent periods have no guaranteed
photometric counterpart. The 35 known transiting systems are a historical
check. Even though the algorithm cannot see their labels, their earlier
survey use and the Kepler contribution to their reference periods prevent
a claim of fresh physical validation. No matched or missed reference in
this panel authorizes a change to the survey.

## Enrollment on 17 December 2026

Use the [main snapshot and exclusions](Enrollment.md) and the
[KBONUS-BKG v1.0 source catalogue](https://archive.stsci.edu/hlsps/kbonus-bkg/catalogs/hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits).
Require a unique KIC to Gaia DR3 identifier in both directions among
catalogue rows with a positive KIC and Gaia DR3 designation. Keep only
hosts present in the station list. Require over 60 arcseconds separation
from the main 384, prior exclusion positions and every other reference.
The Gaia group must also be over 60 arcseconds from all recorded screens,
trials and watches at enrollment.

Within each group order candidates using HMAC-SHA256 with a private
random seed, by planet name or by KIC for spectroscopy. Take the first
eligible hosts up to caps of 10 Gaia, 14 radial velocity and 24 timing
in that order. The roster is fixed before retrieval. Missing inputs
retain their anonymous slots.

### Spectroscopy

Join by exact DR3 source identifier to the [Gaia DR3 two-body orbit
table](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_non--single_stars_tables/ssec_dm_nss_two_body_orbit.html).
Require exactly one entry, an SB1 fit with parameter mask 127, no
processing flags and null photometric observation counts. Use 60–300 days,
at least 15 good primary velocities, significance at least 20, efficiency
at least 0.2, absolute goodness of fit at most 3, spectroscopic period
confidence at least 0.999 and a positive formal relative period error at
most 0.005.

These are exploratory quality cuts for a small overlap. They are looser
than in the [earlier short-period study](../blind/References.md). The
confidence field is defined against Gaussian white noise. The [Gaia SB1
processing study](https://arxiv.org/abs/2410.14372) explains how Gaia
photometry can contribute a trial period, and [Bashi et al.](https://doi.org/10.1093/mnras/stac2928)
show why Gaia periods deserve cross-checks. A spectroscopic solution
independent of the Kepler exposures can still have the wrong period.

Count a match when the absolute fractional difference to the catalogue
period is at most the larger of 0.0002 and three times its formal relative
error. This can be as wide as 1.5%. There is more opportunity for a chance
match among six periods than one. No credit for half or double periods.

### Previously screened transiting planets

Join confirmed [Kepler Objects of Interest](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html)
by planet name to a unique default [Planetary Systems record](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html)
among transiting planets with periods in the search range. Require both
positions within one arcsecond of the station position, both periods
between 60 and 300 days, agreement to 0.02% of the Kepler value and a
positive upper formal period error no larger than 0.02%. Give the
radial-velocity flag precedence when both flags are present. The flags
describe reported evidence for the system. The reference is the
Kepler period, with a fixed 0.02% relative tolerance. It is **not** a
period independently fitted to velocities.

Five selected hosts have another confirmed Kepler planet in this period
range. A different winner can therefore be astrophysically real. A
successful match to the designated planet alone cannot establish that
there is an additional dip worth reporting.

## Reproducing the selection

The [commitment](references.json) provides exact checksums. The private
operator directory `physical` sits inside the main study directory. Use
`reference.py catalog FILE` on the source catalogue to produce
`sources.txt`. Save the [ESA orbit table](https://cdn.gea.esac.esa.int/Gaia/gdr3/Non-single_stars/nss_two_body_orbit/NssTwoBodyOrbit_1.csv.gz)
as `nss.csv.gz`. Save the following two [NASA Exoplanet Archive TAP](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)
CSV responses as `k.csv` and `p.csv` respectively. Live catalogue contents
and row order can change.

```sql
select kepid,kepler_name,koi_period,koi_period_err1,koi_time0bk,
       koi_duration,koi_depth,koi_disposition,koi_pdisposition,ra,dec
from cumulative where koi_period between 60 and 300

select pl_name,hostname,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,
       pl_trandur,pl_rvamp,pl_bmassprov,rv_flag,ttv_flag,default_flag,
       pl_refname,ra,dec
from ps where pl_orbper between 60 and 300 and tran_flag=1
```

For a new replication run `reference.py freeze physical` once, publish its
commitment, then run `reference.py acquire physical` followed by
`reference.py verify physical`. The [archive reader](../harmonic/prepare.py)
checks the target and product identity, completeness and FITS checksums.
The scorer receives only time, flux, error, aperture flux and quarter on
quality-zero, unmasked observations. Full reproduction of the original
selection needs the operator's seed, archival snapshots and private key.
