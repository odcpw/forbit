# Which signals keep coming back?

**16 December 2026.** We ran four experiments across TESS and Pan-STARRS. The blind test cut review work by nearly half and retained every correct pair, but left twice the allowed number of reviews. A separate timing fit predicted the next two events much more precisely. **All changes remain experimental.** The live search and its promotion criteria are unchanged.

## What the experiments measured

| Question | Evidence | Decision |
|---|---|---|
| [Can stellar rotation explain the second signal?](trial/README.md) | On 1,050 fresh southern stars, 49 control stars required review before filtering and 25 after. All 757 correctly recovered injected pairs survived. The [independent rotation model](trial/Rotation.md) left 29 reviews. | The limit was 12. Both filters stay out of production. |
| [When should we observe next?](seasons/README.md) | On the earlier northern sample, fitting individual event times raised the count with both predictions within five minutes of truth from 183 to 566. In a [separately sealed southern comparison](seasons/Transfer.md) the count rose from 220 to 653 of 1,050. | Better precision on planted stable orbits. The original detection count was unchanged. Test on real, independently timed events. |
| [Can we stop as soon as the evidence looks strong?](sequential/README.md) | On previously used data, 16 of 747 proposals crossed both the support and contradiction thresholds during one visit. Limiting each update prevented those reversals but left 200 of 712 correct pairs pending. | Preserve the full history. A gap in coverage can leave a decision open. |
| [Does uncertainty in the path matter?](motion/README.md) | Integrating brightness over plausible paths recovered eight of eight bright injections in one field, up from two. In a later test on the same pixels, 123 of 128 were located correctly and five more were accepted at the wrong positions. Only six of 128 faint injections were recovered. | Only one of six fields supplied three usable nights. Repeat on independent fields and score localization separately. |

## What was in the controls?

Some of the original TESS stars already showed dips. We followed all 23 residual alerts from the single-injection control into an unused third sector, scoring only the underlying observed light curves. [Seventeen repeated](trial/Later.md). Seven of those matched known catalogue periods or half-periods. Ten had no such match in a limited search. None cleared both alternative period models. No discovery claim or specialist referral follows from this result.

The [primary protocol](trial/Protocol.md) preceded generation of all 4,200 cases. We specified the secondary timing question during the scan and committed its predictions before opening the answers. We chose the recurrence analysis after that disclosure and fixed it before acquiring the extra visits. None of the subsequent work changes the original trial result.

## Verify the public records

Run from the repository root in the [scientific Python environment](../round-four/README.md).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd research/round-ten
python -BI trial/record10.py
python -BI trial/verify_rotation.py
python -BI seasons/study.py
python -BI seasons/transfer.py
python -BI sequential/checks.py
python -BI sequential/study.py
python -BI motion/verify.py
```

These checks recount published decisions and run numerical comparisons. The full GPU search on the RTX 3090 also produced byte-identical predictions on replay. Replaying the original observations requires the private enrollment and archive described in each study. Reusing them cannot serve as another blind validation.
