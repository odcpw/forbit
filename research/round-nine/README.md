# fOrbit research 09 · Can the next observations settle a candidate?

**15 December 2026.** A model for evolving stellar variability kept all 712 correct joint detections in a blind test while reducing the number of stars with control alerts from 34 to 18. The full strategy also required a future-sector check. It lost 52 correct pairs and failed both preregistered requirements. **Nothing was promoted.** These experiments use artificial signals in real observations. They make no discovery claim.

[Blind results and audit trail](trial/README.md) · [Protocol](trial/Protocol.md) · [Earlier joint search](../round-eight/README.md)

## Four studies

| Question | What we learned | Evidence |
|---|---|---|
| [1. Could changing starspots explain a second period?](rotation/README.md) | Averaging over evolving patterns at either proposed period reduced wrong period-pair calls from 17 to nine. The number of stars triggering review remained above the limit of 12. | Secondary comparison on 1,050 new northern TESS backgrounds |
| [2. Does another visit restore missing signals?](multi/README.md) | With periods supplied, adding 760 usable visits raised clean recovery from 572 to 831 of 1,050. Allowing for period error helped most across year-long gaps. | Development study on the original southern sample |
| [3. Did the early solution predict later flux?](forecast/README.md) | Of 52 correct pairs lost, 24 lacked enough usable windows and 28 fell short against a competing model. [See why](trial/README.md#what-each-check-cost). | The same blind northern sample as study 1, with a sealed third sector |
| [4. Which patch can keep a moving source in view?](motion/README.md) | Three masks increased effective area from 13.37 to 29.98 arcsec², yet recovered one comparable bright injection in 16 trials. Two masks recovered three. | Development study on Pan-STARRS images, two usable fields out of twelve |

## Reading the blind result

The full search found **656 clean pairs versus 625** for the sequential baseline. “Clean” means recovering two planted periods and epochs while staying silent on all three matched controls. The same method found fewer correct pairs overall. Its gain came from issuing fewer control alerts. There were 152 paired gains and 121 losses. That trade failed the registered improvement test, and 13 stars triggered review against a limit of 12.

The first two sectors determined the proposed periods. The third tested them against 15 rivals, including a signal that disappeared and one that appeared only once. Eligibility required all three observations. The outcome concerns stars with this coverage and the specified persistent signals. The more encouraging activity-only comparison needs its own new trial. The next forecast should distinguish an unobserved event from one observed to be absent.

## Check the evidence

Use the [scientific Python environment](../round-four/README.md). From the repository root, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI research/round-nine/trial/results.py
python -BI research/round-nine/rotation/verify.py
python -BI research/round-nine/forecast/verify.py
python -BI research/round-nine/multi/study.py
```

These commands check 4,200 anonymous decisions and both prediction commitments, compare the fast likelihoods with dense numerical calculations and recount the southern revisit ledger. Full measurement replays require the private archive. See the [motion atlas and replay instructions](motion/README.md) for the image study. The [station](../../station/README.md) continues to use its existing search and manual review rules.

## Replay results

Reconstructing the northern sample from the archive reproduced the original input commitment. A second run on the RTX 3090 reproduced every early prediction and later forecast byte for byte, including rejected cases. The private rejection analysis matched on both machines. The separate revisit ledger, motion coverage, recovery counts and anonymous atlas also reproduced byte for byte on the station. These are checks of reproducibility on the same data. They add no new independent stars or fields.
