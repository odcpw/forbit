# Can two proposed periods predict what comes next?

**The full strategy failed both registered requirements.** On 1,050 fresh TESS backgrounds, it delivered 31 additional clean recoveries over the original sequential search and triggered review on 13 control stars. It also lost 50 clean recoveries relative to the activity check alone. No method advances to production.

[Registered protocol](Protocol.md) · [All paired decisions](pairs.jsonl) · [Overall and group results](result.json) · [Rejection counts](breakdown.json)

## Five paths through the same 4,200 cases

A clean recovery requires correct periods and epochs for both planted signals **and** no alert on any of the three matching controls. A control star counts once even if more than one of its controls raises an alert. All columns below count stars, except that the last three columns show alerts for individual control types.

| Method | Correct pair | Wrong pair | Clean pair | Stars with control alerts | Primary only | Untouched | Binary |
|---|---:|---:|---:|---:|---:|---:|---:|
| Sequential baseline | 728 | 21 | 625 | 158 | 30 | 7 | 144 |
| Joint fit | 712 | 17 | 701 | 34 | 29 | 2 | 17 |
| Joint + evolving activity | 712 | 9 | **706** | 18 | 13 | 1 | 12 |
| Joint + later forecast | 660 | 7 | 655 | 14 | 10 | 0 | 9 |
| Joint + both checks | 660 | 7 | **656** | 13 | 9 | 0 | 9 |

The baseline and joint fit share the two early GPU scans. The joint fit uses extra CPU work and an extra proposal. The last two methods also receive another sector. The registered comparison is the last row versus the first. Rows two through four are diagnostics. Only the preselected contrast could pass this trial.

**Why clean counts alone can mislead.** The full method returned 68 fewer correct pairs than the baseline. Of the baseline’s 728 correct pairs, 103 also triggered at least one control. For the full method only four of 660 did. The net clean gain was driven by reducing review work, with a substantial cost in recovered signals.

## The decision in numbers

1. **Improvement failed.** Among 273 disagreements on clean recovery, the full strategy gained 152 and lost 121. The registered test statistic $E=(3/2)^{152}(1/2)^{121}$ was about $2.19\times10^{-10}$ against a required 40. With 273 disagreements, the rule requires at least 176 gains. Each loss carries a larger log penalty than the reward for a gain. The rule was designed for a much lower loss rate. A small value here does not establish that the method is worse.
2. **Review burden failed.** The observed 13/1,050 is 1.24%. At a mean control risk of 2%, the registered one-sided probability bound was 0.04186, above 0.025. The observed fraction alone cannot certify the required margin. Even one fewer alert would leave the improvement failure.
3. **Robustness failed.** All seven whole-group omissions failed the improvement requirement. Only the omission beginning at sector 53 passed the control requirement. These leave-one-group-out checks share observations.

The [original statistical derivation](../../round-six/transit/Protocol.md) conditions on fixed backgrounds and independent simulation draws. For a single star let $X=1$ on a gain, $-1$ on a loss and zero otherwise. The factor $1+X/2$ has expectation $1+\mathrm{E}[X]/2$. Under a nonpositive mean effect, independence and the arithmetic–geometric mean inequality bound the expectation of the product by one. Markov’s inequality yields the registered threshold. The bound is valid under those assumptions even when the stars differ. The planning calculation assumed at most 1% losses and 0.2% control hosts. The observed rates were 11.52% and 1.24%, so the design power figure cannot describe this regime.

## What each check cost

The [activity model](../rotation/README.md) reduced incorrect pair calls from 17 to nine and stars with control alerts from 34 to 18. It retained all 712 correct joint fits in this sample. Five more became clean. The activity check still exceeded the review limit and was a secondary comparison.

Adding the [forecast](../forecast/README.md) after the activity check removed five more control stars and made two more pairs clean. It also rejected 52 correct pairs. The [diagnostic replay](explain.py) assigns the first unmet requirement, in order of signed depth, available windows, positive events and predictive margin. Reasons can overlap physically.

| First unmet requirement among the 52 | Count |
|---|---:|
| Fewer than two usable, bracketed future windows for at least one component | 24 |
| Insufficient margin over alternating eclipse depths | 11 |
| Insufficient margin over a single period | 6 |
| Insufficient margin over an eclipsing binary | 5 |
| Insufficient margin over smooth periodic variation | 5 |
| Insufficient margin over one isolated event | 1 |

No correct pair was lost first to the sign or positive-event checks. The margin rows identify the strongest rival, including cases where the pair led by less than the required amount. They do not identify the actual astrophysics. The two checks together still accepted seven incorrectly timed or misidentified planted pairs. Zero untouched-series alerts cannot establish survey-wide reliability.

**Next experiment.** Evaluate the activity check as a predeclared comparison against the joint fit on fresh stars. Give the forecast three outcomes on another independent sample. A timing window with inadequate observations should keep the candidate pending. A covered quiet window should count against it. A repeated, well-predicted event can support it. Account for pending cases, additional waiting time and reviewer burden in the comparison. None of the present decisions have been revised.

## What the trial measured

We used [public two-minute TESS SPOC photometry](https://archive.stsci.edu/tess/bulk_downloads.html) in triples of consecutive sectors. The search received the first two sectors without any supplied periods. It had to recover both the periods and the phases. The predictive check received a later sector **only after the early decisions were locked**. “Later” describes observing time within the archive. Eligible stars had sufficient usable data in all three sectors. This is a retrospective holdout, so it cannot measure how often a future visit will be available.

All 3,920 requested products arrived, including first-sector sampling for 1,470 proposals. Of the 1,225 triples, 25 fell short on sampling and 150 were beyond the quotas. The final 1,050 stars supplied 2,299,380 early bins and 1,179,068 later bins, each 26 minutes long. Median first-to-last spans were 52.23 early days and 24.61 later days. Day 65 fell within the later time range of every triple, though it could fall in a gap.

Every star contributed one paired test. The four related cases were the same light curve with two planted trains, with the primary alone, untouched, and with two eclipses sharing the primary period. The [generator](../../round-seven/transit/trial.py) samples depths of 0.9–3.5% for the first component and 0.2–0.9% for the other. Approximately one draw in ten is exactly 2:1 and another tenth is near 2:1. Both trains repeat with constant timing and depth. Small planets, changing depths and moving transit times need separate tests. The background can already contain astrophysical signals. Control alerts count review work, even when a real signal caused one.

[Selection rules](Protocol.md) used an ordered archive draw and recorded exclusion lists. A separate Astropy check on all 1,225 sky-eligible proposals found minimum separations of 3.19 arcminutes from one another, 6.25 arcminutes from 377,308 historical stellar positions and 24.51 arcminutes from 1,599 motion field centers. The minimum ecliptic latitude was +63.84°. Sky freshness applies to the histories examined. Stars in these overlapping TESS footprints can share instrumental artifacts. The statistical unit is an independent draw on a fixed stellar background.

## Why use two kinds of evidence?

- The [rotation comparison](../rotation/README.md) gives a changing stellar pattern a chance to explain either proposed period. It averages over the activity models under all four transit hypotheses on the original normalized early data. It can reject a proposed pair but cannot propose another.
- The [future-sector comparison](../forecast/README.md) compares 225 coherent timing combinations with 15 rival explanations. It averages predictions using the earlier observations. A quiet, observed time at a predicted dip can count against a pair. A gap cannot. It also requires two bracketed positive events per component. The forecast is computed even for pairs vetoed by the activity fit.

The two scores reuse early observations. Combining them means requiring both to pass. Multiplying their evidence ratios would count shared data twice.

## Audit trail

The order is visible in public Git history. The [protocol and scorer](https://github.com/odcpw/forbit/commit/064f1ad07d878ebf5ba49840a76ac36a40d40ca7) preceded injection. The [descriptive breakdown](https://github.com/odcpw/forbit/commit/290b27ba102ab288539b17768a1f930eab392a8d) was fixed before scoring. It has no role in the vote. Three further commitments bound the inputs and decisions.

1. [Inputs, implementation, draws and assignments](https://github.com/odcpw/forbit/commit/b712b02e26256ec2104dea78a04eed4e173c88b2) before the early search.
2. [Early clocks and activity decisions](https://github.com/odcpw/forbit/commit/67ddf03b0cd538660171490845482d51adb75e68) before sending the withheld arrays to the scorer.
3. [Later forecasts](https://github.com/odcpw/forbit/commit/a9aad9ff2b414b3eaa19e9ef83a5cdcacf68cce7) before combining predictions with the assignments.

These commitments provide procedural separation within one project. An independent team did not hold the answers. Identifiers, exact positions, archive files and draw keys remain private.

## Reproduction

From the repository root with the [scientific Python environment](../../round-four/README.md), run

```sh
python -BI research/round-nine/trial/results.py
```

This verifies the frozen sources, anonymous assignment and prediction hashes, clock matches, all five decision paths and all seven group omissions. Each line of [pairs.jsonl](pairs.jsonl) contains the starting sector, generator group, planted clocks and four opaque tags followed by four decisions. The case order is pair, primary, untouched and binary. For the planted pair each decision record gives the two search outputs in relative days, followed by the two flags on the joint pair. For controls the clock arrays are replaced by their hashes. Comparing to the hash of an empty array recovers the alert flag. This public check can reconstruct the decision from the record. The private photometry is needed to repeat the measurement.

For a custodian replay of the frozen archive set `ROOT` to the original private directory, `COPY` to an empty directory on the GPU host and `STATION` to the matching station source directory. Run from this trial directory on each machine. Keep the keys on the custodian side.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Custodian. Verify archive checksums, enrollment, injection and all input hashes.
python -BI make.py replay "$ROOT"
# Scorer. Copy only early/, cases.json and lock.json from ROOT/anonymous into COPY.
python -BI run.py search "$COPY" --station "$STATION"
cmp "$COPY/sealed.json" sealed.json
# Now supply future/ from ROOT/anonymous.
python -BI run.py forecast "$COPY"
cmp "$COPY/forecast-seal.json" forecast-seal.json
# After disclosure, on the scorer with the published ledger.
python -BI explain.py "$COPY" | cmp - breakdown.json
```

Running a new study requires a new preregistration and disjoint data. Replaying these files cannot supply fresh validation.
