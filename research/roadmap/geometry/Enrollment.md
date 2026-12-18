# A fresh test of identifying asymmetric eclipses

Reserve 384 backgrounds from 5,391 eligible positions in the read-only
18 December 2026 08:27 UTC station snapshot. Apply the [same selection
rules](../joint17/Enrollment.md) with 2,794 previously used or reserved
systems, the prior field list, live screening, trial and watchlist
exclusions, and 60 arcseconds of separation. No replacements. Apply
the [catalogue filter](../lattice/Physical.md) again. This supplies 24
historical Kepler binaries and no new Gaia comparison.

Use [cohort.py](cohort.py) with `roster freeze WORK` and
`panel freeze WORK/real`. Publish [roster](enrollment.json) and
[panel](references.json) commitments before the corresponding
`acquire` and `verify` steps. All development uses earlier samples.

Keep all 14 versions and the [previous comparisons](../detuning/).
Test a separate research question. Can an early choice among several
periods and geometries identify a displaced secondary dip in later
observations without flagging coincident eclipses or ordinary controls?
Pairs on each fresh background supply targeted challenges. The main
seven versions remain separate for safety and recovery measurements.
Keep all failures. Freeze code, scoring and evidence rules before creating
the injections, then publish assignments before scoring and forecasts
before the only label join. This test cannot change live decisions.
