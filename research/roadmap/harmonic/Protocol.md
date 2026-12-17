# 05 and 17 · Does every skipped eclipse repeat?

A 90-day forecast might sample every tenth dip of a nine-day eclipsing
binary. Even if the other nine dips are visible, a real additional signal
could occur at the 90-day times. Test both questions separately.

This is a conditional experiment on proposed long periods. The diagnostic
gets the long period P, epoch and width, as it would downstream of a search.
It gets no short period, source ID, intervention type or reference depth.
Its output is a warning for review. No outcome can discard a candidate,
change rankings, trigger contact or establish the origin of the light.

## Freeze and blind

Use 128 distinct KICs drawn by keyed hash from the private snapshot
of 24,090 targets taken 17 December 2026 at 10:53 UTC. They have at least
15 quarters, magnitude between 11 and 15, an empty planet list and no
screen or trial in the station tables at selection. This describes freshness
against those records only. Other studies could have examined the stars.
Commit the pool, secret and selection digests and the code before downloading
the public [KBONUS-BKG](https://doi.org/10.17909/7jbr-w430) stitched
measurements. No replacements. Retain missing products and unsupported
outcomes. Check identity and FITS checksums. Use quality-zero, unmasked,
finite positive PSF flat flux divided by each quarter's median.

Draw a secret integer multiplier n per host, uniformly within four balanced
bands (2–4, 5–15, 16–32, 33–64). Draw P uniformly from 61 to 100 days,
epoch uniform over one cycle, width uniform from 0.085 to 0.14 days and
primary depth log uniform from 2,000 to 16,000 ppm. Use trapezoids with
12–35% ingress and five exposure samples per long cadence.

Each background contributes the following six versions. All interventions
use the original observation times and the same proposed long clock.

| Arm | Added depth train |
|---|---|
| untouched | None |
| long | One dip every P |
| short | One dip every P/n, including the P times |
| both | Short train plus an extra half-depth at each P time |
| faint | Short train plus an extra tenth-depth at each P time |
| offset | Full long train and full short train displaced by 0.31 short cycles |

The coincident additions represent the superposition of two independent
flux losses. The faint case deliberately falls inside the equivalence
band. A repeat warning on this case still hides a second physical cause.
The injection follows pipeline flattening. This does not test detrending,
period discovery, source localization, or an independent population of
physical systems. The idealized timings omit clock drift.

Score each version separately under a secret opaque token. Transfer only
the time series, quarters, long clock and cryptographic receipts. The
keys and intervention tags stay with the operator. Commit the prediction
and receipt digests before joining any predictions to the draw key.
The same team operates both stages.

## Frozen diagnostic

For each centre, average the positive flux loss within ±0.45 widths.
Subtract a linear interpolation between the means in the flank windows
0.6 to 1.5 widths away. Interpolate at the actual mean observation time.
Require at least two samples and 0.6 widths of nominal cadence count in
each of the three windows, all within one quarter. Gaps contribute no
negative evidence.

Denote event depths by d. With independent equal-variance cadence noise
σ² and right flank weight w, the variance of a single depth is

    σ² (1/Ncentre + (1−w)²/Nleft + w²/Nright).

Use the scaled median absolute deviation of adjacent flux differences
divided by √2 for σ (floor one ppm). Use the median across events with
scale 1.2534 / √N times the larger of the event MAD scaled by 1.4826 and
the median propagated error. These are working scales. Correlated errors,
few events and scanning many multipliers preclude Gaussian significance
or confidence claims.

In quarters through 11, try n = 2,…,64 subject to P/n ≥ 4 widths.
For each n evaluate every intermediate centre, excluding multiples of P.
Choose the largest median depth divided by its scale (smallest n on ties).
Keep that n fixed on quarters after 11. In each portion require at least
two anchor events and four intermediate events, each set in two or more
quarters. Inadequate support yields an abstention.

The simple comparator requires anchor A and intermediate B to clear 4
and 6 working scales respectively in each portion. To call a repeat
the guarded rule additionally requires both conditions in each portion

    A − 0.75 B ≥ 2 √(sA² + 0.75² sB²)
    1.25 B − A ≥ 2 √(sA² + 1.25² sB²).

Failing to measure a difference does not suffice. If A − B clears three
combined scales in both portions flag extra depth. Otherwise leave the
contrast unresolved. Even a repeat can contain a weaker additional event.

## Decision and feasibility

On pure short trains count success only for the correct n **and** a
repeat. Count one harmful host if any of long, both or offset receives a
repeat. Report the faint stress test and untouched controls separately.
Publish all arms and per-band counts. Treat coverage failures as misses
in recovery. For the harm calculation use the number with support in all
arms and include any harms on partially supported hosts in the numerator.

Two working diagnostic targets, each with a one-sided binomial tail
threshold of 0.025, are recovery above 50% and harmful calls below 5%.
Require ≥110 complete hosts. At 128 hosts at least 76 recoveries and at
most one harmful host can pass. The same harm limit holds with 110 complete.
Under independent, equal-rate host assumptions with full support, at
68% recovery and 0.5% harm, exact binomial powers are 98.4% and 86.5%.
The union bound gives at least 84.9% for both. This is a planning model.
Cross-host systematics, the balanced design and loss of support limit
interpretation. Exact rates and reasons for abstention take precedence.

A miss on any gate ends this comparison. Even a pass only justifies a
separate test on actual search proposals with independent physical labels.
No automated rejection is authorized, especially given the faint case.
