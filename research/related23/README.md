# Which Kepler signals share a clock?

A repeated dip in several light curves could come from one variable star leaking into neighbouring apertures, a common detector effect, or different stars with similar periods. [The joint review](../../station/related_signals.py) looks for ways to tell those explanations apart. It leaves the original search, ranks and decisions untouched.

On 23 December 2026 the station check found 52 direct timing matches among 27 of 125 reviewed stars. They formed eight connected groups. A chain from A to B to C puts all three in one investigation. Only the measured links count as direct matches. There may be no timing agreement between A and C. These groups cannot tell us how many distinct astrophysical sources we have.

## Reading the evidence

1. **Compare the clocks.** The [timing scan](../../station/coincidence.py) checks pairs within one degree across the Kepler mission at ratios 1:1, 2:1, 3:1, 4:1 and 3:2. It bounds the phase drift at both ends of the shared sequence. We use only current reviewed refits here. Unreviewed peaks cannot join two groups. A missing link outside those search limits is inconclusive.
2. **Compare observed depths.** Pair predicted windows one-to-one within the timing tolerance, using only positive-numbered quarters with a measured depth on both stars. Keep negative depths too. For each quarter with at least eight pairs and variation in both series, calculate Spearman rank correlation. The median across quarters gives each quarter one vote. Repeat on the simpler aperture extraction (SAP) where available. Both extractions use the same observations.
3. **Break event alignment.** Within each usable quarter rotate one series forward and backward by one paired event and average the two correlations. Compare their quarter median (`shift_rho`) with the aligned median (`rho`). A larger aligned value suggests testing shared variation in the pixels. The lag can span a data gap and wraps the quarter boundary. This is a descriptive control. It supplies neither a calibrated probability nor independent confirmation. Missing correlations stay null.
4. **Test competing explanations.** Equal original target IDs suggest shared input pixels. Refit both sky positions together. For different IDs, compare detector channels, quarterly rotations and other stars on the detector. For harmonic links, inspect each star’s median dip in observed windows wholly away from the other predicted dip, allowing one cadence of margin. An unobserved partner event is insufficient to count a window as off-phase. A distinct clock needs support in unused, spatially resolved observations.

One dip on A can be paired with both B and C. `paired_windows` counts both comparisons. `distinct_host_windows` counts each participating (star, cycle) once. `reused_host_windows` counts those used in multiple comparisons. Even the distinct count can include correlated measurements of one physical event.

## Reproduce on the station

Run `.venv/bin/python -BI station/related_signals.py --compact` from the station checkout. Omit `--compact` for pair measurements and input run IDs. The command reads the station database and retained reports locally. No catalogue service or raw pixel download is required.

The report checks each run against its content hash, identity, coordinates, fitted clock and event cycles. It reproduces the reviewed graph and checks the corresponding links in the timing snapshot. A missing, inconsistent or older-than-one-hour snapshot yields `recomputed` with the reason. Missing or inconsistent source evidence yields `incomplete` and unknown counts. The roster hash identifies the set of reviewed runs and the software hashes identify both analysis files. Results can change as new reviews arrive.
