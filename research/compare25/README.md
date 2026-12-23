# Which star produced the signal?

**Neither rule worked well on weak signals. Keep both out of the live survey.** In a blind injection benchmark on real TESS data, each method correctly assigned just **one of the 96 weakest signals**. For the 94 weak cases we could measure, fOrbit's raw choices split exactly 47 right and 47 wrong. The published solver picked the correct side 65 times before rejection. We are retiring this rule for weak transit localization. The code stays available for replay.

## Held-out comparison

Each field had two proposed stars and a known frequency. One trial placed a transit-like dip on a proposed star. Three controls used the unmodified background, a different location or a different frequency. Each method could decline. We counted a field as having an error if it chose the wrong star for the dip or accepted **any** control. The [rules](Protocol.md) set the same nominal 5% error budget on separate calibration sectors.

| Held-out outcome | fOrbit | TESS_Localize with our decision rule |
|---|---:|---:|
| Correct raw choices before rejection, out of 181 measurable | 122 | 123 |
| Correct accepted assignments, out of 192 enrolled | 32 (16.7%) | 15 (7.8%) |
| Wrong accepted assignments | 2 | 5 |
| Declined or unmeasurable | 158 | 172 |
| Calls on unmodified backgrounds | 4 | 8 |
| Calls on a signal from a third position | 4 | 6 |
| Calls on the wrong frequency | 4 | 12 |
| Measurable fields with any error | 4/181 (2.2%) | 12/181 (6.6%) |
| One-sided 95% upper error bound assuming independent fields | 4.99% | 10.52% |

Controls within a field overlap. All 11 fields without positive uncertainties throughout their locked samples were in the test set. They stay in the recovery denominator. Both methods finished all 181 measurable test fields.

**Why the larger recovery count does not establish a win.** The two methods made almost the same number of correct choices before rejection. The gap appeared when they decided which choices to accept. Both made errors on 2 of 64 calibration fields, yet their error rates diverged on new sectors. The reference missed the required error bound. Two reference fits also raised exceptions during calibration. The predeclared comparison therefore failed. We did not move either threshold after opening the test key.

The paired counts were 5 correct for both, 27 for fOrbit alone, 10 for the reference alone and 150 for neither. The difference was 8.85 percentage points. Its one-sided sector sign-flip probability was 0.0293 under the assumed symmetry of sector differences. That calculation cannot override the failed safeguards. The binomial upper bounds can also be too optimistic when fields share observing conditions.

| Injected depth relative to the star | Enrolled | fOrbit correct | Reference correct |
|---|---:|---:|---:|
| 500 ppm | 48 | 0 | 1 |
| 1,500 ppm | 48 | 1 | 0 |
| 5,000 ppm | 48 | 10 | 4 |
| 15,000 ppm | 48 | 21 | 10 |

**Follow-up checks after unblinding.** On all four fOrbit error fields, the assigned star stayed the same across the positive trial and all three controls. This included two nominal successes where the unmodified image alone produced the same answer. Of the 32 fOrbit and 15 reference successes, 30 and 11 respectively had all three controls silent. These checks help explain the failures. They do not replace the registered outcome. Both calibration exceptions reproduced inside the installed reference's response-fitting code on two controls from one background. There was no attempt to repair the package and rerun for a better score.
## What the numbers can establish

The task was to assign a signal with a **supplied frequency** to either of two stars or decline. This comparison uses the [TESS_Localize 0.7.6 solver](https://github.com/Higgins00/TESS-Localize) with its automatic PCA and calibrated detector responses. We supplied two fixed positions in place of a live Gaia query. The rule for turning the fit into a decision is ours. We applied the [authors' significance recommendation](https://arxiv.org/pdf/2204.06020#page=14) and calibrated the remaining confidence threshold on separate sectors.

fOrbit uses a single visit, the same positions and the same four harmonics. The previous [forced two-visit score](../where24/) is retired. This test does not compare full planet searches or cover all existing localization software.

Transit-like deficits were injected into real backgrounds. The signal generator uses one measured detector response node at the nearest subpixel phase. TESS_Localize interpolates the same underlying instrument grid. That overlap could favour the reference. Neither method is tested here on a newly identified real planet. There were 256 backgrounds and four related cases per background. Counting those as 1,024 independent experiments would inflate the evidence.

## Audit trail

- [Enrolment](https://github.com/odcpw/forbit/commit/7586151) preceded retrieval. We isolated 64 calibration and 192 test fields by sector. The private exclusion inventories have hashes in the [roster](roster.json). They screen recorded earlier exposures. They cannot prove that nobody ever saw this sky.
- The [protocol, code and hidden assignment commitments](https://github.com/odcpw/forbit/commit/5af376c) and [coverage lock](https://github.com/odcpw/forbit/commit/3ce2579) preceded the first brightness read. All 256 cutouts passed geometry and cadence checks. Eleven later failed the finite flux or positive uncertainty requirement. They were retained as unresolved. No substitutions.
- **Deviation before scoring.** Input generation stopped on a 13-pixel response model that ended inside the 9-pixel cutout. We [extended it by zero outside the model](https://github.com/odcpw/forbit/commit/a9fe671) after opening the data. All 419 already generated cases matched byte for byte. No scores existed at the time. Assignments, imagery, eligibility, decision rules and thresholds were unchanged.
- We published [both arms' anonymized predictions](https://github.com/odcpw/forbit/commit/52608e9) before using either answer file. We then published [calibration thresholds](https://github.com/odcpw/forbit/commit/7cb9e42) before opening the test assignments. The [release plan changed](Release.md). Both sets of assignments remain private. The same operator controlled the files and the run.
- [Results](results.json) were independently recounted from fitted powers, likelihoods and significance ratios. A fresh MAST download of the first held-out field in roster order reproduced all four numerical inputs exactly and all eight arm decisions. The FITS container hashes changed. Fitted positions differed by less than a billionth of a pixel. Only one field underwent that fresh-download check.

## Verification

From the repository root, the public audit needs Python 3.10 or newer and no astronomy packages.

```sh
H=research/compare25
python3 -BI "$H/check.py" "$H"
```

It checks hashes, anonymous decision scores, counts of failures, internal totals, binomial bounds and the sector calculation. **Public readers cannot independently establish which assignments were right.** That requires the withheld answer files. The code reports which level of verification ran.

With both original assignment files in a private copy of this directory, the same command also reconstructs each calibration cut and held-out decision. For an individual raw replay in that private copy, use the pinned Linux environment.

```sh
uv venv --python 3.11.18 .venv-benchmark
P=.venv-benchmark/bin/python
uv pip install --python "$P" -r "$H/requirements.txt"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
"$P" -BI "$H/evaluate.py" calibrate | cmp - "$H/thresholds.json"
"$P" -BI "$H/evaluate.py" test | cmp - "$H/results.json"
"$P" -BI "$H/replay.py" 02a5203ab240
```

[Replay](replay.py) fetches a [TESScut](https://mast.stsci.edu/tesscut/) and 25 [response files](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/) for its detector into temporary storage. It checks timing, positions and hashes of the numerical inputs before repeating the fits. Repeating this experiment now checks reproducibility. The fields are no longer blind.

This analysis uses data collected by the TESS mission and obtained from the Mikulski Archive for Space Telescopes (MAST). Funding for TESS is provided by the NASA Explorer Program.
