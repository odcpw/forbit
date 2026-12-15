# Admission before a blind run

The [power calculator](power.py) separates two questions. Could a proposed test reliably detect an effect of interest? Are there enough eligible observations to run that test once? Neither answer is a discovery decision.

## How to use it

1. Commit the method, comparator, direction, effect assumptions, roster rules and minimum sample for every endpoint. Choose the **independent unit** first. A host contributes one pair. Overlapping scenes, repeated visits and alternate injections must share a block or be held out. A field or night used for calibration cannot count again for validation. Derive block identities using the design's spatial, temporal and catalogue matching rule. The calculator cannot infer correlated sky positions from arbitrary names.
2. Run `python -I power.py blind/plan.json physical/plan.json motion/plan.json` here to check the planned sample sizes. A failed design cannot start. Resolve the sample size or the design **before** any scoring, using separate development data. Do not choose effect sizes from the held-out results.
3. Before generating hidden cases, use `authorize(plan, groups, spent)` with verified eligible block IDs per named sample and all prior exclusions. Endpoints sharing subjects use the same sample. Check for simultaneous support on every required visit and all arms. Where support depends on a result, retain failures in the denominator and plan using conservative unconditional event probabilities. A capacity count alone cannot validate the effect assumptions.
4. The [LRc03 runner](blind/trial.py) calls the gate, recomputes the frozen enrollment and records code, input and roster hashes. Its separate processes commit scenes and anonymized decisions before the answer key. Missing hosts or changed code stop scoring. Use new output paths for future experiments. Replays of opened keys never create fresh evidence.

`python -I capacity.py` reproduces the [admission report](admission.json) for this release. The physical and moving-object designs are prospective only. A statistical pass cannot make a spent roster fresh. The previous round's unsupported stress test would have failed even its count check. It had 15 eligible hosts for minimum counts of 20 and 30.

## Calculation

For each planned study, divide a one-sided family error allowance of 0.05 by its number of named endpoints. Each plan addresses one research question. There is no pooled claim across all three studies. A future selection among many designs on the same reserve would require an additional multiplicity plan.

For paired recovery, g and l are the **unconditional** chances of a gain and loss on one host. With n independent hosts, the number of discordances D is binomial with parameters n and g+l. Conditional on D, gains follow a binomial distribution with parameters D and g/(g+l). At the equal-recovery null the conditional probability is one half. We integrate the chance of crossing that exact rejection threshold over all D including zero. No discordances give no evidence of superiority. See [Fagerland, Lydersen and Laake on conditional McNemar testing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3716987/) and [the matched-pair power reference](https://www.psychologie.hhu.de/fileadmin/redaktion/Fakultaeten/Mathematisch-Naturwissenschaftliche_Fakultaet/Psychologie/AAP/gpower/GPowerManual.pdf#page=14).

For a rate endpoint we find the last count allowed by the null lower tail or the first count allowed by the upper tail. We then calculate its probability of passing at the proposed alternative. Discrete cutoffs make power nonmonotone at adjacent sample sizes. Recompute for the exact registered size.

All endpoints must pass. The floor on their joint power is max(0, 1 − Σ(1 − powerᵢ)). This conservative bound permits dependence between endpoints. It still assumes independent and identically distributed blocks within each endpoint. The current policy requires a lower bound of at least 90% and an exact eligible roster. The fitted effect may differ from the assumed effect. Correlated detector errors and uncertain source identities can invalidate a model even at high planned power.

## What could make these trials fail?

* **Fixed clocks.** Under the registered 6% gain, 1% loss and 0.2% single acceptance rates, 384 hosts give a 92.43% floor. A 4.5% gain reduces the bound to 77.44%. Increasing the single acceptance assumption to 0.5% alone lowers it to 66.54%. A positive result would apply only to supplied clocks on this run.
* **Attribution.** The proposed 150 binary, 150 blend and 2,000 planet hosts give a 94.06% floor at the stated alternatives. They need independent source identification and external truth. Neither simulated velocities nor catalogue flags for the background stars qualify.
* **Moving objects.** With 256 blocks per group the wrong-link endpoint alone has 38.11% power and the joint floor is 3.61%. A low floor is not an estimate of the actual joint probability. At 768 blocks per group the bound is 92.16%. The same field cannot supply hundreds of independent blocks by shifting injected sources.

This gate applies to the new research workflow. It leaves historical sealed trials, live production scoring, manual specialist outreach and the CUDA scheduler unchanged.
