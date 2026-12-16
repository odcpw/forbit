# Can we stop after the first convincing forecast?

**Development study, 16 December 2026.** On the [previous three-sector sample](../../round-nine/trial/README.md), 16 of 747 proposals crossed both the support and contradiction boundaries during a single later visit. Limiting the influence of each new batch eliminated opposite crossings in this replay, but left **200 of 712 correct pairs pending**. The safer operational choice is to retain the whole evidence history and keep inadequate coverage pending. Neither method qualifies for promotion.

[Monitor](monitor.py) · [Numerical checks](checks.py) · [Replay](study.py) · [Decision histories](votes.tsv) · [Counts](summary.json)

## Measurement

The original search found periods and phases in two TESS sectors. We held those proposals fixed and replayed the third sector chronologically. Each look contains three complete 1.5-day noise blocks, with partial coverage at the boundaries of the visit. The first look ends at the end of the third block counted from the first observed sample's block. Empty looks advance calendar time without adding evidence. The last look uses the available tail.

The 1,050 stars contributed four related cases apiece. The joint search proposed 777 pairs across 4,200 cases. We verified that our final support decisions at threshold 20 agree with **all 777** of the [original forecast votes](../../round-nine/trial/forecast-seal.json). The main replay below tracks the 747 proposals also passing the earlier activity check. These include 712 correctly timed planted pairs, nine incorrectly recovered pairs, 13 primary-only controls, one untouched control and 12 binary controls. The original controls can contain real variability.

We use three states.

- **Supported.** Two bracketed positive events per clock, positive early modal depths and enough predictive evidence against every rival.
- **Contradicted.** Each clock had at least two usable, bracketed opportunities and the rival mixture crossed the opposing evidence boundary. This describes tension with the fitted pair. It can happen even for a genuine planted signal.
- **Pending.** Too few opportunities, insufficient support from individual dips or fitted depths, weak separation, or conflicting evidence. A covered, quiet window contributes actual observations. A missing window contributes no inferred flux.

### What happened to the 712 correct pairs?

At the original threshold of 20, 660 ended supported. Of the 52 previously withheld pairs, 24 had inadequate windows, eight still had indecisive evidence and 20 ended contradicted. Among those 20 the strongest rival was an alternating-depth signal nine times, a single periodic train six times, an eclipse model three times and a smooth wave twice. The injection is known in this replay. These outcomes expose ambiguity and model error.

| First decisive result | End supported | End contradicted | End pending |
|---|---:|---:|---:|
| Supported | 657 | 10 | 2 |
| Contradicted | 3 | 10 | 2 |
| No decision | 0 | 0 | 28 |

Across **all 747** proposals, 11 switched from first support to final contradiction and four in the other direction. One more crossed both boundaries but did not end on the opposite side. Fourteen of these 16 cases were correct pairs and two were binary controls. Stopping at first decision would consume 2,383 of 4,577 available looks, including all looks on unresolved cases. The median first decision among resolved cases came at look three, within 13.5 days of the first timestamp. These are replay timings, with no estimate of live latency or GPU savings.

### Sensitivity and review burden

| Rule | Correct pairs supported at end | Clean at first decision | Clean at end | Clean at end with all controls resolved | Control stars supported | Control stars supported or pending | Cases crossing both ways |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ratio 5 | 661 | 664 | 657 | 656 | 13 | 14 | 19 |
| Ratio 20 | 660 | 664 | 656 | 655 | 13 | 14 | 16 |
| Ratio 100 | 658 | 663 | 654 | 653 | 13 | 14 | 13 |
| Ratio 1,000 | 646 | 654 | 642 | 641 | 13 | 14 | 12 |
| Bounded updates, 20 | 508 | 526 | 505 | 502 | 9 | 16 | 0 |

Clean recovery across 1,050 hosts requires correct support and no supported matched control. The stricter resolved column also excludes any pending matched control. Cases without an upstream proposal never enter follow-up. Each control star counts once across all three controls. Control columns refer to the end of the visit. With early stopping, each case uses its own first crossing or remains pending at the end. The thresholds and bounded update are exploratory. The bounded version was developed after inspecting the ordinary paths.

The bounded method gave 508 supports, four contradictions and 200 pending outcomes on correct pairs. It used 3,412 looks under first stopping with a median decision at look four among resolved proposals. Twenty-three early supports across all proposals became pending by the end. Its lower control count hides additional unresolved cases. None of these comparisons constitutes fresh evidence for production.

## Sequential likelihoods

Use the [earlier Gaussian model and timing mixtures](../../round-nine/forecast/README.md). Condition on the training record, the frozen proposal, enrollment and the **whole visit time mask**. Each new block supplies projected flux contrasts after whitening and removing a constant and slope. The monitor never splits one of these blocks across looks. Full-sector normalization used the original visit median before injection. The mask and normalization make this a chronological replay on processed data. A live stream needs a prospective calibration and observation model.

For model $M$, timing or pulse choice $j$ and observed prefix $1:k$, let $\ell_{M,j}(T,1:k)$ be the joint log evidence against the common noise model after integrating signed depths and a shared noise variance. We append only the new block's Gram matrix of response and templates and its residual rank. The prior enters once. With fixed weights $w_{M,j}$ define

$$
S_{M,k}=\log\sum_j w_{M,j}\exp\ell_{M,j}(T,1:k)
        -\log\sum_j w_{M,j}\exp\ell_{M,j}(T)
        =\log\frac{q_M(Y_{1:k}\mid T)}{q_0(Y_{1:k}\mid T)}.
$$

At look zero all scores are zero. Let $P$ denote the pair and $R$ one of 15 rivals. For $D_{R,k}=S_{P,k}-S_{R,k}$, the **new** density ratio is

$$
r_{R,k}=\exp(D_{R,k}-D_{R,k-1})
=\frac{q_P(Y_k\mid T,Y_{1:k-1})}{q_R(Y_k\mid T,Y_{1:k-1})}.
$$

Multiplying the cumulative ratios at every look would count early measurements repeatedly. Our product of increments telescopes to $\exp D_{R,k}$.

### One pulse with partially observed timing

An isolated event rival uses one of the two trains once during the visit. At each timing node, identify all $m$ conjunctions of that train intersecting an actual exposure in the full scheduled mask. Give each weight $1/m$ within the node. For a prefix, a conjunction that has yet to be observed has a zero pulse column so far, retaining its original mass. If all conjunctions fall in gaps, use one zero column with unit weight. A pulse crossing a batch boundary keeps its identity. Reassigning all probability to events already seen at each look would change the earlier marginal distributions and break the sequential calculation.

This handles absent samples and observations truncated by gaps. Clipped flux, informative censoring and nondetections given only as upper limits would need their own observation likelihoods. A new or extended visit cannot reuse this one-pulse prior by silently changing its horizon.

### Support, contradiction and optional stopping

For the ordinary rule let

$$
A_k=\min_R \exp D_{R,k},\qquad
B_k=\frac1{15}\sum_R\exp(-D_{R,k}).
$$

Support requires $A_k\ge h$ and contradiction requires $B_k\ge h$, subject to the event conditions above. Under any correctly specified rival predictive law, its pair-to-rival ratio is a nonnegative martingale starting at one. The minimum lies below that ratio at every look. Ville's inequality bounds the probability of **ever** crossing the support boundary by $1/h$ under that rival. The bound also holds under a fixed mixture of the rivals by averaging probabilities. Under the pair law the reverse ratios and their fixed mean are martingales, yielding the corresponding bound for contradiction. The minimum need not itself be a martingale. The event conditions only restrict the set of crossings. See [Ramdas, Grünwald, Vovk and Shafer on anytime-valid inference](https://arxiv.org/abs/2210.01948).

The second rule limits the contribution of one batch. For $g(r)=\min(4,1/4+3r/4)$ use

$$
A_k^\star=\min_R\prod_{i\le k}g(r_{R,i}),\qquad
B_k^\star=\frac1{15}\sum_R\prod_{i\le k}g(1/r_{R,i}).
$$

Each factor lies between $1/4$ and $4$. Under its denominator law its conditional mean is at most one, since the affine expression has conditional mean one and clipping can only reduce it. The products are thus nonnegative supermartingales under the respective laws. The same domination and mixture arguments apply. A missing batch gives exactly one. No two batches can clear 20. If both bounds clear the threshold together, the monitor returns pending.

These inequalities concern **one** fixed rule and one proposal whose projected flux follows the specified predictive distribution. They give no error guarantee across model selection, unknown calibration errors, real stars, fixed injected parameters, related controls, many sky positions or thresholds chosen after inspecting results. The TESS injection experiment does not draw from the conjugate predictive laws. The stated bounds cannot be substituted for empirical survey calibration.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md). Run from this directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI checks.py
python -BI study.py
```

The first command compares a prefix to dense conditional Student densities in original coordinates, distinguishes fixed pulse weights from a changing prefix prior, compares all final scores to the older batch implementation and checks repeated input, quiet windows, isolated events and gaps. The largest absolute log discrepancy locally was $1.21\times10^{-13}$. The second checks the original assignments, forecast votes and recounts [summary.json](summary.json) from [votes.tsv](votes.tsv). Each tab-separated row contains the original anonymous tag, strongest terminal rival family, and five chronological paths in table order. Each character denotes one look. S and C are support and contradiction. Pending reasons are W for coverage, D for depth, E for too few positive events, U for insufficient separation and X for conflict.

For a full replay set `ARCHIVE` to the earlier private `anonymous` directory containing the original early and future arrays, cases, lock and predictions. Choose a new output directory outside the repository.

```sh
python -BI study.py --archive "$ARCHIVE" --output "$OUTPUT" --workers 3
cmp "$OUTPUT/summary.json" summary.json
cmp "$OUTPUT/votes.tsv" votes.tsv
```

Applications can construct `Monitor(train_t, train_y, clocks, visit_times)` with increasing relative days, per-sector normalized flux deviations and two rows of period, epoch and duration in days. Submit the next `slice(monitor.seen, monitor.stops[monitor.step])` from the fixed visit timeline to `advance(times, flux)`. Each returned look exposes `state()`, `reason()` and cumulative scores. The default threshold is 20. Pass `bounded=True` to inspect the alternative. Duplicate, missing or reordered scheduled samples fail the update. A time without a measurement belongs outside the visit mask.
