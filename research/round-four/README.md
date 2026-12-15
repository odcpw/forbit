# fOrbit research 04 · Which signals survive independent checks?

**15 December 2026.** We tested three ways to recover weak signals while limiting spurious findings. No method in this release is authorized for production, and no object is claimed as a discovery. This release includes [automatic statistical power checks](Power.md), a [frozen new trial](blind/README.md) and the reasons to withhold each method.

| Question | Most useful result | Why it stays experimental |
|---|---|---|
| [Can we recover a second transit?](adaptive/README.md) | On 183 previously studied CoRoT stars, a guarded refit recovered 159 planted pairs versus 142 for a comparison using separated events. | The comparison was chosen after seeing the data. The adaptive blend itself recovered no extra hosts and reintroduced some bias. |
| [Which source dimmed?](physical/README.md) | An independent astrometric reference prevented 279 false offset flags when synthetic source assignments were reversed. | Reversing the reference as well produced 277 false flags. Actual catalogue context cannot establish the source of a simulated eclipse. |
| [Can two weak nights corroborate a track?](motion/README.md) | Requiring support on both nights recovered 45 of 120 faint planted tracks versus 31 for independent peaks linked by an orbit. | It raised eight control alerts versus four. A retrospective zero-alert cutoff left both methods at three recoveries. Nine real exposures came from one previously used field. |

**The new blind trial stopped before generating labels.** We retrieved 1,152 CoRoT files from LRc03. Only 311 stars met the frozen proximity and coverage rules, short of 384. Under the registered assumptions the joint power lower bound fell from 92.43% to 79.33%. There is no fresh recovery result. [Enrollment and exclusions](blind/README.md)

## How to read the evidence

The 732 old transit cases, 7,082 control records and 1,320 simulated motion cases are development material. A pair of injections on one host shares an instrument background. Repeated injections on the same field share pixels. We count independence at the level specified in the study, never by adding these totals.

[Trial admission](admission.json) separates planned power from actual eligibility. The independent CoRoT test uses given periods and times. Even a positive result would need a new end-to-end validation that searches unknown periods and measures review volume. The attribution study lacks new externally adjudicated systems. The motion study lacks enough independent field and night blocks. Specialist review remains manual.

## Reproduce the work

Use the adjacent [round-three files](../round-three/README.md) from the same checkout. The measured environment used Linux x86-64, Python 3.13.15, NumPy 2.5.5, SciPy 1.18.1 and Astropy 8.0.3. Exact floating-point comparisons can be platform dependent. Run the following in this directory. The first two commands need the Python environment and no network, telescope or station.

```sh
python -BI capacity.py
python -BI verify.py
```

The default check recalculates power, catalogue summaries from anonymous cells, the simulated physical experiment and motion decisions from the score ledger. It checks whether any outcomes exist for a blocked trial. For a full refit, first restore [round-three CoRoT inputs](../round-three/blind/acquire.py), the [nine ZTF exposures](motion/README.md#replay) and [new CoRoT files](blind/README.md). Then run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -BI verify.py --refit
```

A complete cache avoids network requests. On a cache miss the enrollment script may try the original NASA archive. Private station records, raw observations and personal identifiers are excluded from the release. Retrieving fresh metadata from the live station is optional. A retry of the same inputs checks reproducibility only.
