# Would more samples fix the failed stress experiment?

This is a power check after the original labels were opened. We included all 192 previously inspected files, including neighbours, and used new synthetic draws. No independent sample was spent here.

The original trial averaged three clean 512-second exposures per bin. For this check we kept native samples with zero status and rescaled time by three before applying the same dimensionless geometry. The injected periods, widths and gaps are therefore shorter in physical time. This changes the experiment in more ways than increasing the sampling rate. It cannot estimate a cadence effect in isolation.

The median number of estimable separated events rose from one to 20. The original method accepted only one single-source case, short of the 20 needed to measure suppression under our design. Of 43 accepted pairs, the nominal and wider masks each kept 23. Masking can remove useful sensitivity. This design should stay out of a new blind round until the measured coverage and noise permit both comparisons.

After obtaining the CoRoT sources, run `python -B preflight.py | diff - summary.json`. No prior decisions are overwritten.
