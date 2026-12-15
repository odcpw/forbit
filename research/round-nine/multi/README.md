# Can another TESS sector rescue a short transit search?

**Development study, 15 December 2026.** A second visit restored adequate sampling on 275 of the 404 previously unsupported stars. The existing guarded measurement recovered 251 of those planted pairs. Across the full original sample clean recoveries rose from **572 to 831 of 1,050** (54.48% to 79.14%). One primary-only case triggered an alert. These are the same stars and planted clocks as before. The experiment cannot establish blind discovery performance or justify promotion.

[Anonymous decisions](results.tsv) · [Aggregate counts](summary.json)

## Where the gain came from

We obtained all 761 selected later observations. One failed the original sampling requirements and 289 stars had no later listing in the chosen sectors. The 760 usable revisits began 26.1 to 2,557.9 days after their initial sectors, with a median separation of 31.8 days. The other 290 stars keep their original decisions. A clean recovery requires an alert on the pair and silence on the primary alone. Both observations contain real stellar variability and synthetic injected signals. This initial comparison supplies the periods to high precision, with the original small epoch offsets.

| Time between first valid bins | Hosts | Initial clean | Combined clean | Gains | Losses | Combined single alerts |
|---|---:|---:|---:|---:|---:|---:|
| Under 365 days | 512 | 288 | 465 | 179 | 2 | 0 |
| At least 365 days | 248 | 139 | 221 | 83 | 1 | 1 |
| No usable later visit | 290 | 145 | 145 | 0 | 0 | 0 |
| All | 1,050 | 572 | 831 | 262 | 3 | 1 |

Coverage sufficient to attempt a recovery increased from 646 to 921. Every previously supported star retained that coverage. Of the 129 still unsupported, 122 lacked usable later data and seven had inadequate coverage even with a revisit.

| Earlier sampling limitation | Hosts | Reobserved | Regained coverage | Recovered cleanly |
|---|---:|---:|---:|---:|
| Primary train | 1 | 1 | 1 | 1 |
| Secondary train | 208 | 138 | 132 | 124 |
| Comparison phases | 195 | 143 | 142 | 126 |
| All previously unsupported | 404 | 282 | 275 | 251 |

## What if the period is slightly wrong?

This separate development comparison uses only the **760** stars with two usable visits. It supplies an approximate secondary period with simulated log-period error of 100 parts per million at one standard deviation. Each variant must distinguish the intended period from half and twice that period, and find support in both visits. Its decision rule differs from the guarded measurement above.

| Timing model | Clean, short gap | Clean, long gap | Clean, all | Single alerts | Wrong double-period calls on pairs | Clean with shifted second visit |
|---|---:|---:|---:|---:|---:|---:|
| Treat noisy clock as exact | 448 | 107 | 555 | 0 | 3 | 549 |
| Propagate uncertainty | 451 | 205 | 656 | 1 | 6 | 651 |
| Also allow a visit timing shift | 452 | 205 | 657 | 3 | 6 | 655 |

Propagating clock uncertainty gained 103 clean recoveries and lost two. The long-gap group accounted for 98 of the 101 net gains. The same model accepted one matched single and made six double-period calls on planted pairs. No model reported the half-period on these unshifted pairs. The optional displacement model gained only one additional clean unshifted pair and raised the single count from one to three.

The most useful next test would estimate the period uncertainty from a genuinely earlier search and measure later recoveries and impostors on new stars. The synthetic uncertainty here was generated to match the assumed prior. The long-gap group has different stars and observing conditions from the short-gap group, so group differences cannot be attributed to elapsed time alone.

## Which observations?

[Selection](sectors.py) · [Timestamp and injection checks](prepare.py)

We retained all 1,050 southern stars, camera backgrounds and random injection keys from the [TESS transfer](../../round-eight/transfer/README.md). We searched the [MAST sector lists](https://archive.stsci.edu/tess/bulk_downloads.html) for later 120-second SPOC products in sectors 2–13, 27–39, 61–69 and 87–96. Some lists were cached from previous work. This is a bounded survey of available products. We attempted the first later match in sector order per star, without selecting on the depth or outcome of the first sector. All 761 offers fit our cap of 850. Two had already been in the earlier download pool as additional products of the same stars. The observing pattern may favor stars near the ecliptic pole or frequently requested targets.

We checked the [TESS time convention](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf), TIC identity, sector, coordinates within ten arcseconds, byte hashes and FITS checksums. We required barycentric TDB timestamps at exposure midpoints in days from JD 2457000. We applied the same 13-sample bins and quality cuts as before. A second calculation using cadence-number groups recovered every qualifying bin time to within $10^{-9}$ days. Each sector uses its own outlier-resistant median normalization. The combined series uses elapsed time from the first accepted bin of the first sector. We keep the entire gap in the time coordinate and add no artificial samples.

For both original scenes we continued the same synthetic orbits and depths on the second sector's real noise. The first segment reproduced the original 2,100 input hashes. The main comparison runs the unchanged [guarded measurement](../../round-four/adaptive/standalone.py) with the supplied clock estimates and recomputes [necessary coverage](../../round-eight/transfer/support.py) from timestamps alone. No event's local fit can use samples from both visits. For hosts lacking a usable second sector we retain their original decision and coverage. The mechanism still assumes constant periods, and its original pooled noise estimate does not model changing detector precision.

## How the clock stress works

[Scoring code](uncertainty.py) · [Study driver](study.py)

An error in period accumulates across many cycles, a concern for [long-term TESS follow-up](https://arxiv.org/abs/1906.02197). We perturb the supplied secondary period $P$ to $\widehat P=P\exp(10^{-4}Z)$ with a deterministic standard-normal draw per opaque host tag. This is a sensitivity experiment with a specified noise level. It does not measure the instrument's period uncertainty. The primary clock stays supplied. We mask its predicted centers to half its width plus two bins. Secondary widths remain supplied.

All three variants compare the nominal train, half its period, twice its period with equal weight on the two possible parities, and no secondary dip. They use the same original pair, matched single and an extra paired scene with the later secondary train shifted by either +26 or −26 minutes. A separate reproducible draw chooses the sign. The shift is constant over that visit. This simple timing excursion omits complex transit timing variations.

- **Fixed** uses the perturbed period and supplied epoch unchanged.
- **Propagated** averages likelihoods over one common epoch and log-period error across both visits. At cycle $j$, $t_j=e+jP$. A common error shifts two events by correlated amounts, with approximate covariance $\sigma_e^2+jk\sigma_P^2$ for cycles $j,k$ under independent epoch and period errors. We enumerate this joint prediction. We use three-node Gauss–Legendre integration over the generator's uniform epoch error of ±0.25 bin and discrete normal weights spanning ±4 standard deviations in log period. The period grid limits first-order adjacent timing increments to half a bin at the end of the series. The center of the grid is the fixed prediction.
- **Timing** also integrates over a second-sector displacement of −26, 0 or +26 minutes with weights 1/4, 1/2, 1/4. The grid contains the deliberately planted timing alternatives, which favors this model on that stress.

For each sector remove a local constant and slope from both the negative flux and each exposure-averaged box template in two-day blocks. Estimate a sector-specific noise scale by the median absolute deviation of detrended flux divided by 0.67449 with a floor of $10^{-6}$. Write $x,y$ for the projected template and negative flux divided by that scale. For common nonnegative fractional depth $d$ with half-normal prior scale $\tau=0.01$, let $A=\sum x^2$, $b=\sum xy$, $k=A+\tau^{-2}$ and $z=b/\sqrt{k}$. Direct integration of $\exp(bd-Ad^2/2)$ against the prior gives the natural log likelihood ratio against zero depth

$$
\ell=-\tfrac12\log(1+\tau^2 A)+\tfrac12z^2+\log[2\Phi(z)].
$$

The two sector contributions to $A$ and $b$ are additive. Average likelihoods over each model's timing grid, then take logs. Subtracting the first-visit log ratio from the combined log ratio measures the contribution of the later data under the working model. Require at least five log units of early evidence for the winning family, at least five additional units from the later visit and a combined lead of at least five over every rival including the null. In synthetic checks a later-only dip could dominate the combined score. This motivated the early requirement before scoring the archive. Independent Gaussian residuals, constant depth and the plug-in noise scale are approximations. The thresholds are exploratory and the supplied clocks bypass the global search. There is no discovery probability here.

As numerical checks, direct quadrature of the half-normal integral agreed to within $5\times10^{-13}$ log units across 36 synthetic cases. Independent least squares agreed with the block projection to $5\times10^{-14}$ on irregular samples. Scoring paired and single rows separately reproduced the corresponding vectorized decisions on a synthetic example. With gaps of 30, 720 and 2,500 days the diagnostic rejected a set of synthetic one-visit-only events. Adding a common sector offset and slope left decisions unchanged in the same examples. On the first 32 stars in each time group ordered by SHA-256 of `clock-grid/` and the anonymous pair tag, doubling the log-period grid density and using five epoch nodes instead of three left every decision unchanged.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md). From here the public check verifies the original ledger and recomputes the new counts from [results.tsv](results.tsv).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI study.py
```

The original pair tags identify the rows. The combined column has two bits in single and pair order. Each clock-stress column has three decisions in single, pair and shifted-pair order. Here 0 means no call, 1 nominal, 2 half, 3 double and a dash unobserved. Recovery requires a nominal pair call and no single alert. Timing-only eligibility remains separate. All comparisons within one row reuse one host.

The custodian can replay the exact observations from the original private transfer directory and the supplementary files, frozen lists and receipts. Use new private output directories. Only the initial `sectors.py` acquisition needs network access. The other steps can run offline.

```sh
# For a separate acquisition only, using an empty later-sector directory.
python -BI sectors.py "$ORIGINAL" "$LATER"

# For the original archive, start here with the saved later-sector directory.
python -BI prepare.py "$ORIGINAL" "$LATER" "$PACKET"
python -BI study.py --packet "$PACKET" --output "$CHECK"
cmp "$CHECK/results.tsv" results.tsv
cmp "$CHECK/summary.json" summary.json
```

All host identifiers, seeds, archives and prepared arrays stay private. The compact packet suffices to replay measurements. The original FITS products and keys are needed to audit the time reconstruction and injected samples.
