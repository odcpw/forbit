# When should a second telescope change a decision?

This is one independently specified synthetic trial. Compare the frozen
first-instrument procedure with a procedure that may use a later series.
They receive the same proposed periods. A passing result would warrant a
new blind study on real observations. All production rules stay unchanged.

## Population

The [generator](trial.py) draws 4,096 systems. It uses independent random
streams per host and instrument under a new seed and a separate
`selective-v2` domain. It reuses the [earlier generator](../joint/challenge.py)
at revision 0b253bf for the period bank, type mixture, first observing
schedule, exposure smoothing and scoring tolerance. No previous hosts,
measurements, outcomes or study reservations enter this trial.

Each system has five candidate periods, including harmonic and close
alternatives. The phase error of the nominal proposal accumulates up to
0.48 event widths over 1,400 days. The nominal first-instrument strength
is log-uniform from 3.5 to 24 in noise units before sampling. Its scale
assumes 4,500 exposures and a rectangular event. The depth cannot exceed
3.5%. The first instrument observes 15 sparse windows. Independent
noise-scale errors range from 0.85 to 1.25 per window. Correlated
fluctuations, local excursions, baseline shifts and shared stellar
modulation enter both series.

| Later observation mode | Frequency | Nominal noise relative to K at 30 minutes | Duration |
|---|---:|---:|---|
| Short | 15% | 1.0–3.0 | 2–7 days |
| Noisy | 25% | 3.0–8.0 | 1–3 visits of 21–27 days |
| Ordinary | 40% | 1.0–2.6 | 1–3 visits of 21–27 days |
| Precise | 20% | 0.65–1.3 | 1–2 visits of 21–27 days |

The precise series samples every ten minutes and scales its per-exposure
error up by √3. Others sample every half hour. All have gaps. Depth in
the later band is 8–40% of the initial depth in one fifth of systems,
otherwise 45–115%. Fifteen percent have an additional timing offset of
up to 0.4 event widths. A second source contaminates the later band with
a differently phased train in 10% of every class. The centroid series
is unavailable on one quarter of hosts.

The only positive class is a coherent train on the intended star (45%).
The controls are noise and ordinary stellar activity (17%), blends (10%),
binaries with a secondary eclipse (10%), periodic instrumental events
confined to K (10%) and oscillations (8%). The injected rates and
observing schedules define a stress test. They do not estimate sky
prevalence. Real binaries may themselves be interesting. Proposals are
supplied independently of the flux, so this tests ranking and vetoes,
not recovery of missing candidate periods.

## One primary decision

Use 1,024 independent groups of four consecutive hosts. Each method
gets one review slot per group. Submit the highest finite rank among
non-abstentions, breaking ties by smallest opaque ID. Empty slots get
zero successes. A success requires a target and a period whose drift
over 1,400 days is at most half an injected event width. Phase accuracy
and source localization are outside this score.

Let W count groups correct only for the selective method, L only for
the first instrument. Under equal or worse selective yield, conditional
on discordance, W is stochastically bounded above by a binomial with
W + L trials and success probability one half. Require **both** a
one-sided exact upper tail at most 0.025 and **at least 32 net correct
gains** (3.125% of slots). No subgroup can override that decision.

The following observed safety checks must also pass.

- No increase in false reviews, reviews spent on controls, wrong
  periods on genuine targets, or unused slots.
- No reduction in correct **pre-queue nominations** on all targets,
  on faint targets, or on targets where the second telescope has
  weak sensitivity. These are three separate comparisons.
- Faint means nominal K strength at most eight. Weak means the
  root sum of squared injected primary depths divided pointwise
  by reported T errors is below three, using the actual surviving
  cadences. Calculate this idealized known-template diagnostic only
  in the evaluator. It ignores correlated noise. Report the subset
  with no dip sampled as an extra diagnostic. The subsets overlap.

These counts do not establish population noninferiority. Conditional
binomial tails averaged over the random discordance count give primary
power 80.5% at W and L probabilities 0.08 and 0.04, 94.6% at 0.10 and
0.05, and only 46.6% at 0.06 and 0.03. These planning scenarios exclude
the additional safety checks. The power for the complete gate is unknown.

## Custody

1. Commit the generator and protocol first. Run
   `python -BI trial.py prepare PRIVATE_DIR` once. Commit its printed
   seed hash and both locked detectors before producing any systems.
2. Iterate `trial.hosts(seed_bytes)`. Supply only the allowed measurements
   and five proposals to each detector in isolation. K alone cannot
   see T or any statistics computed from T. Discard the final truth
   item immediately. Keep the opaque ID, order and seed away from
   both procedures. Each measurement tuple is (band, time in days,
   fractional flux, reported error, segment, dx, dy). Missing centroid
   arrays are both None.
3. Commit the SHA-256 of the complete JSON forecasts before revealing
   any labels. Map each ID to
   `[[K_period_or_null, rank], [selective_period_or_null, rank]]`.
   The score key `joint` denotes the selective arm. Run
   `python -BI trial.py score PRIVATE_DIR predictions.json --sha256 FORECAST_HASH --seed-hash SEED_HASH`.
   Disclose all gates. Never optimize and reclaim this draw as blind.
   Only unchanged technical retries and independent recounts are valid.

The operator controls both processes. Commitments bind the reported
files and cannot prove nobody looked at the hidden answers.
