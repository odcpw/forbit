# 05 and 17 · Which short orbit did the search recover?

On the [last real sample](../competing/References.md) the selectors
agreed on every host. This time we deliberately choose known eclipsing
binaries that can produce many different peaks between 60 and 300 days.
We choose from catalogue metadata before retrieving photometry. Whether
the selectors actually disagree remains an outcome.

The [commitment](references.json) fixes 80 hosts and one reference
period per host. All are new to the recorded station screens, trials
and watchlist. Their binary classifications were already public.

| Group | Slots | Source of the period used for scoring |
|---|---:|---|
| `rv` | 12 | Gaia DR3 radial velocities |
| `eclipse` | 44 | Gaia DR3 G-band photometry |
| `kepler` | 24 | Previously published periods from the Kepler exposures being scored |

Keep the three results separate. The first two use observations
independent of Kepler. All three use Kepler information to select
targets. The last group measures agreement on reused data.

## One submitted period and one divisor

For a binary with reference period $p$ days, the number of exact
integer multiples in the search is

$$
N(p)=\max\left(0,
\min(64,\lfloor300/p\rfloor)-
\max(2,\lceil60/p\rceil)+1\right).
$$

A 1-day orbit allows five multiples, a 5-day orbit allows 49 and a
30-day orbit allows nine. Two choices can identify the same binary
while disagreeing substantially on the long period. A match to *some*
multiple is easier than identifying the right divisor.

After the forecast seal, use [`match`](physical.py) once per locked
choice. For long period $P$, selected divisor $n$ and reference
uncertainty $s_p$, define

$$
d = |P/(np)-1|,\qquad
\epsilon=\max(0.0002,3s_p/p).
$$

- `exact` requires a reported $n$ between 2 and 64 with $d\le\epsilon$.
  Missing inputs or absent fits earn no recovery. Count once per host.
- `multiple` allows any of the 63 divisors. It diagnoses whether a
  plausible divisor was available for the chosen long period.
- `half` and `double` record agreement with $p/2$ and $2p$ separately.
  Similar primary and secondary eclipses can cause this ambiguity.
  Neither earns exact credit.
- `kepler_exact` compares the submitted $P/n$ to the Kepler catalogue
  at fixed relative tolerance 0.0002. Keep the assigned Gaia reference
  even when catalogues disagree. The Kepler-only group uses that
  fixed tolerance throughout.

Report the whole group alongside changes on hosts where the proposed
clocks differ. Count gains, losses and ties in exact agreement. Two
wrong predictions can also tie. A small number of switches limits
what we can learn. Period agreement does not validate phase, source
localization, excess depth, or a new companion. A missing long-period
reference leaves any extra signal unlabelled. This panel cannot
authorize promotion or external contact.

## How the targets were chosen

Start with the [Kepler Eclipsing Binary Catalog](https://keplerebs.villanova.edu/about)
and the [main enrollment](Enrollment.md). Require one entry per KIC,
period 1–30 days, positive relative error at most 0.0002, a valid
Galactic position within two arcseconds of the station and a unique
KIC ↔ Gaia DR3 link in the KBONUS source table. Require over 60
arcseconds separation from the main sample, earlier exclusions and
fields, every recorded screen, trial or watch, and other chosen hosts.

Assign each host to its first applicable group. Within each group
prefer reference periods of at least two days, then order by a keyed
random permutation. Selection imposes no agreement requirement between
Gaia and Kepler. We inspected aggregate catalogue counts to set cuts
and sizes. The scoring process receives only quality-filtered observation arrays
identified by opaque tokens.

1. **Radial velocities.** Require a single row in the [Gaia DR3
   two-body table](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_non--single_stars_tables/ssec_dm_nss_two_body_orbit.html),
   a full SB1 or SB2 mask, no photometry counts and no processing flags
   except SB2 bit 23. Require at least 12 good velocities per component,
   significance at least 15, efficiency at least 0.2, absolute goodness
   of fit at most 5, period confidence at least 0.99, period 1–30 days
   and positive relative error at most 0.0005. These are exploratory
   cuts looser than [our strict SB1 screen](../blind/References.md).
   [Gosset et al.](https://arxiv.org/abs/2410.14372) describe how Gaia
   photometry can supply trial periods and why formal errors alone
   cannot rule out aliases.
2. **Gaia eclipses.** Use the [Gaia G-band eclipse fit](https://arxiv.org/abs/2211.00929).
   Require positive primary depth, global ranking at least 0.4, period
   1–30 days and positive relative frequency error at most 0.0001.
   Convert frequency $f$ to $p=1/f$ with first-order error
   $s_p=s_f/f^2$. Sparse sampling and half-period ambiguities remain.
3. **Kepler only.** Require absence from both Gaia tables above.
   Draw eight hosts each in $[5,8)$, $[8,16)$ and $[16,30]$ days.
   This extends the period coverage where fewer Gaia periods qualified.

## Reproducing the enrollment

In the private study directory, place the four files below in `real/`.
Exact input digests are in the [commitment](references.json).
Catalogue contents or row order can change.

- `keb.csv` from the [Villanova CSV export](https://keplerebs.villanova.edu/?format=file_csv).
- `sources.txt` and `nss.csv.gz` as in [the earlier catalogue recipe](../competing/References.md).
- `cu7.csv` from [ESA Gaia TAP](https://gea.esac.esa.int/tap-server/tap/sync)
  in CSV format with MAXREC 200000. The source identifier interval
  covers the KBONUS DR3 identifiers.

```sql
SELECT source_id, frequency, frequency_error, global_ranking,
       derived_primary_ecl_depth, derived_primary_ecl_duration,
       derived_secondary_ecl_depth, model_type
FROM gaiadr3.vari_eclipsing_binary
WHERE source_id BETWEEN 2049000000000000000 AND 2144000000000000000
```

Run `python -BI physical.py freeze /path/to/study/real` once for a new
replication. Publish the resulting commitment before `acquire`, then
run `verify` with the same path. Verification repeats selection from
the private seed and checks the archive and packet digests. Keep
unavailable slots. The original operator needs the frozen station
snapshot, catalogues and private seed to reproduce the original draw.
