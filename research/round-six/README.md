# fOrbit research 06 · Does the gain survive a different set of stars?

**15 December 2026.** A blind comparison found 124 more planted second signals across 1,050 stars. The methods were given the orbital clocks. The live search is unchanged. No new astronomical object is claimed.

| Question | Measured result | Remaining limitation |
|---|---|---|
| [Can a guarded fit recover more second dips?](transit/README.md) | 807 versus 683 paired recoveries on real CoRoT backgrounds. Both methods accepted zero matched singles. Both gates passed with every observing run omitted in turn. | Only fixed-clock, synthetic signals. The comparison needs a fresh test that includes searching for the clocks. |
| [Which star dimmed?](physical/README.md) | Three TESS image events matched published clocks on hosts with usable velocity schedules. One had ground timings across at least two cycles. A synthetic example showed how a velocity trend could mimic a binary. | Catalogue timing agreement cannot identify the dimming star. The proposed check can also miss a genuine binary with poor phase coverage. No adjudicated cases. |
| [How large should a moving-object image be?](motion/README.md) | Wider cutouts of 24 Pan-STARRS exposures restored possible paths in all four development fields. At 32 arcseconds per hour five of 24 tested directions had coverage, up from zero. | The same dates and exposures were reused. ZTF image queries still failed. There are no fresh moving-object validation blocks here. |

## Check the public evidence

Run from the repository root with the [scientific Python environment](../round-four/README.md). These commands work offline.

```sh
python -BI research/round-six/transit/validate.py
python -BI research/round-six/physical/cadence.py
python -BI research/round-six/motion/plan.py --hours 25 --rate 32
```

The first command checks the paired decision from all 2,100 anonymous votes. The second demonstrates the sampling problem with simulated velocities. The last sizes an image from a proposed observing span and speed. Exact observational replays require the original private archives. The [previous collection](../round-five/README.md) explains their provenance.

## Next test

Freeze candidate generation before obtaining another blind sample. Hide the second period and epoch, give both methods the same search budget, and count alerts per star and correct recoveries at a fixed review budget. Include primary-only stars, untouched observations, alias periods and astrophysical impostors. Keep all seven tested runs out of any claim about transfer to new observing runs. Predeclare the sample, power and error controls before looking at outcomes.
