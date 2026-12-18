# 17 · A short-period mask can hide a real long-period dip

**18 December 2026 · Stop this version.** Searching the residual light
curve helped when a brighter short signal was present. It also removed
most recoveries of an isolated long signal. This cost fails the
[predeclared safety requirement](Protocol.md). The station keeps its
existing rules.

## Same stars, different light curves

On 100 retired backgrounds, add a long-period dimming, a short-period
dimming, both, or neither. The periods and phases were drawn separately.
Use the early quarters to choose one long period for each procedure.
Use the same original data to check both clocks. The 98 complete
backgrounds and two missing ones are the same across all four rows.

| Version | Second search ran | Correct proposals | Correct after checks | Other alerts |
|---|---:|---:|---:|---:|
| Long alone | 85 | 48 → 9 | 41 → 4 | 0 → 0 |
| Long and short | 98 | 1 → 40 | 1 → 27 | 81 → 2 |
| Short alone | 98 | — | — | 82 → 2 |
| Unchanged | 58 | — | — | 0 → 0 |

Arrows compare the expanded search with the procedure that can replace
its choice after a short-period mask and a new local background fit.
An alert here means a 60–300 day fit passed the extended checks before
catalogue screening. A short-period signal can produce a convincing
multiple. These are neither independent sources nor planets. The
unchanged backgrounds have no assigned truth.

* **Long alone.** One gain and 38 losses. In 37 of the losses the
  new proposal missed the period or phase. The other still agreed
  but failed later checks.
* **Both.** The new procedure retained the original recovery and
  gained 26. Thirteen more new proposals had the correct period
  and phase but failed verification.
* **Quiet windows.** In the original procedure none of the four
  versions produced a measured off-phase score above five. After
  masking we saw three such scores in 76 measurable short-only
  versions and one in 79 measurable two-signal versions. The
  [full recount](report.json) also reports unavailable comparisons.
  Coverage changed with the chosen period. This diagnostic did not
  enter the decisions.

The 392 repeated original grids returned the same six peaks each
time. Numerical repeatability cannot prevent a systematically bad
choice. The trial used the original 100 development stars. It cannot
measure a sky rate or a new-host error rate.

## After the test · What did we erase?

We [replayed](diagnose.py) every one of the 339 second searches.
Each reproduced its early choice. The operator independently rebuilt
the input time stamps and verified the retained time stamps against
the station before comparing them with injected event centers.
The following counts are [diagnostics](attribution.json) made after
the pilot closed.

Of 38 lost isolated recoveries, **34** had a fitted short period
within 0.02% of a division of the injected period by an integer
of at least two, and the mask removed more than half their in-event
samples. Eleven lost every in-event sample. Overall 2,386 of 2,837
in-event samples were removed across those 38 cases. By contrast,
the 26 gains with both signals present lost only 25 of 1,759.
An in-event sample here has its center strictly inside the injected
duration, without weighting by integrated flux. The attribution
does not isolate the effect of detrending or explain every failure.

The failure led us to ask whether there is evidence of
**intervening** dips. For example, a short clock a third as long as
the true one predicts two extra eclipses between successive real
events. A high score driven entirely by the shared events is
insufficient grounds to mask them.

## Can a simpler check protect the long signal?

**Keep the simpler check for a new experiment.** On 23 of the 26
backgrounds where masking helped with two signals, it lost the same
long injection when the short one was absent. We already knew this
when we [designed this comparison](Intervening.md).

Before accepting the second search, check that the short dip repeats
in both flux measurements and beats two shifted timings. Use only early
data to make this decision. As a comparison, repeat the check excluding
observations near the original long dips. This asks whether removing
shared events earns its extra calculation.

| Early rule | Long only, correct | Both, correct | Both, wrong alert | Short only, long alert | Unchanged, alert |
|---|---:|---:|---:|---:|---:|
| Original | 41 | 1 | 81 | 82 | 0 |
| Switch whenever available | 4 | 27 | 2 | 2 | 0 |
| Require short-period support | 40 | 27 | 2 | 2 | 0 |
| Also exclude shared windows | 40 | 27 | 2 | 2 | 0 |

Each column has 98 measured backgrounds and two missing. The two
columns for both signals describe the same decisions. Every row uses
the existing later checks. No new observation entered this comparison.

* The simpler rule **retained 39 of 41** isolated recoveries, lost two
  and gained one. With both signals it retained one and gained 26.
  It made the desired choice in both versions on 22 of the 23
  backgrounds with opposing results.
* The extra exclusion changed **zero of 339** available switch
  decisions. Both rules switched 240 times and kept the original
  99 times. We drop the extra step. Both clear the six requirements
  for **designing** a larger trial, exactly at the permitted net
  loss of one isolated recovery.
* Short injections were strong (2,000–16,000 ppm). The check switched
  on all 98 complete short-only and all 98 combined examples. The
  same imposed dip was applied to both flux measurements. This
  cannot test source attribution, independent weak signals, or how
  often unrelated stars would reach a human reviewer. Twenty-four
  unchanged cases also switched, though none passed later checks.

The [design and input hashes](https://github.com/odcpw/forbit/commit/dd39058)
preceded the early measurements. We [sealed](https://github.com/odcpw/forbit/commit/6bd85e9)
the choices before joining them to the already public outcomes.
Two machines returned identical choices. A separate calculation
walking individual cycles agreed on all 678 choices. This is a
retrospective comparison on the same development stars.

## Recount

The order of commitments was [design](https://github.com/odcpw/forbit/commit/2e61d9c),
[inputs](https://github.com/odcpw/forbit/commit/978e285),
[early choices](https://github.com/odcpw/forbit/commit/da4c670)
and [later decisions](https://github.com/odcpw/forbit/commit/b7db4c3).
An operator calculation independent of the public counter reproduced
the decisions from the period and phase records. From this directory
reproduce the anonymous tally with the research dependencies.

```sh
python -BI count.py | cmp - report.json
python -BI intervening.py | cmp - intervening-report.json
```

The [original votes](votes.json) and [switch decisions](switches.json)
use the same row order. The first switch entry uses all early data,
the second excludes shared windows. A null entry means no second search.
These records establish the published tally and commitment order.
Verifying the private join, rebuilding the masks and repeating the raw
fits require the operator inputs.
