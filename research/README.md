# A paired test of transit searches on the RTX 3090

**Decision, 12 December 2026.** Keep the existing two-pass search. The experimental filter recovered one more injected period than the existing first pass. Its advantage reversed on the second group. When tried after both existing passes, it added no correct detections. There is a useful speed result here and insufficient evidence for a new detection method.

## What we tested

| Search, one pass | Correct first choice | Correct among six | Correct and passed verification | Median search | Search with verification |
|---|---:|---:|---:|---:|---:|
| fOrbit | 41/64 | 44/64 | 37/64 | 0.093 s | 0.209 s |
| fOrbit with experimental filter | 42/64 | 44/64 | 38/64 | 0.199 s | 0.313 s |
| GTLS 2.2.7 | 43/64 | 44/64 | 36/64 | 2.184 s | 2.301 s |
| GTLS with the same filter | 44/64 | 45/64 | 37/64 | 2.154 s | 2.286 s |

The existing two passes together recovered 39/64. GTLS had the highest first-choice count among the three primary approaches. The shared downstream check changed their ordering. The experimental filter gained three correct detections over GTLS and lost one. The exact two-sided paired test gives p = 0.625. None of the 64 inverted curves passed the station, filtered station or unfiltered GTLS with the common verification. This small study cannot establish superior sensitivity or statistical equivalence. The first 32 filtered recoveries were 18 versus 16 for the station. On the next 32 the result was 20 versus 21.

These are wall times for one short-period search on already cleaned data. They exclude downloads, FITS processing, long-period searches, follow-up, calibration and deliberate sleeps. Each implementation uses its own grid and models in the same 0.7–60 day range. Median trial counts were 50,424 for fOrbit and 101,344 for GTLS. GTLS uses its fast periodogram mode and default template settings. It does more per trial. The 11-fold difference for the search plus common verification applies only to these configurations. The services continued running. A shared GPU lock serialized searches. GTLS starts timing after lock acquisition. The fOrbit timer includes any wait on its two kernel calls. Cold starts, device load, host preprocessing and run order were not controlled for a publication benchmark.

**Known planets.** The filtered search recovered 13 of 15 previously studied planets. The current first pass and GTLS each recovered 12. The additional recovery was Kepler-349 b at 5.929732 days with a later-quarter S/N of 8.477. The current masked retry on this star also missed it. The three masked results are saved in `masked-controls.json`. The prior use of this archive makes these development controls. This one positive result is worth replicating independently.

## Selection and scoring

We froze two disjoint sets of 32 eligible stars from the rolling [KBONUS-BKG archive](https://archive.stsci.edu/hlsp/kbonus-bkg), with no confirmed planets listed in the local selection and at least 10,000 clean points on each side of the quarter split. This sample favors good coverage. The measurement is on real noise after the usual quality cuts. Transit injection after cleaning bypasses any transit loss in initial preprocessing.

For each star we multiplied its measured flux by one limb-darkened transit generated with batman. A deterministic seed from its KIC number sets a period between 1.5 and 35 days, phase and impact parameter. The nominal planet-to-star area ratio cycles through 100, 250, 500 and 1,000 ppm, with 16 examples per level. The model uses solar density, circular orbits, fixed quadratic limb darkening and 13 samples per exposure. These are simplified planet models. The search receives no injected parameters.

Only observations through quarter 11 generate trial periods. Six peaks separated by at least approximately 0.3% feed the same Astropy box fits and timing refinement on unfiltered measurements. The fit is frozen for the later quarters. A correct recovery must match the period within 200 ppm and pass the station checks. Harmonics count as misses. Inverted, uninjected light curves probe false alarms. An inverted real light curve is an imperfect negative control. The additional test in `matched.py` gives GTLS the very same experimental filter for proposal generation. It uses injected curves only. The separate `recheck.py` analysis asks whether adding a filtered third search after the two existing searches would help. The 15 known controls with a planet withheld from subtraction come from a previously used development archive.

## Research informing the comparison

- [Hu et al., GTLS](https://doi.org/10.48550/arXiv.2607.00348) describe GPU transit-template scoring. We ran the [public package](https://github.com/Farthing-0/GTLS) on our own inputs. The preprint's hardware and experiment differ.
- [Zheng et al., SPLS](https://doi.org/10.3847/1538-3881/ae2679) fit local trends jointly with transits. Our cheaper experiment applies a quadratic Savitzky–Golay filter on continuous runs of 61 or more samples, estimates local scatter, limits extreme residuals and reduces the weights at gaps. It keeps the original flux for verification. The experiment does not implement SPLS.
- [Talens et al.](https://doi.org/10.1051/0004-6361/202660423) compare filtering choices on simulated PLATO measurements. Their analysis motivated checking the combination of searches rather than selecting the best result on each individual target. Their reported percentages are on different inputs.
- [The Kepler detection-limit study](https://doi.org/10.1093/mnras/stag419) evaluates completeness at a fixed false-alarm rate. Our small inverted sample cannot establish a comparable rate. The next study should fix the operating threshold on separate controls and evaluate once on new targets with realistic stellar parameters and injections before detrending.
- [TransitNet](https://arxiv.org/abs/2606.18932) and [DELOS](https://arxiv.org/abs/2605.29428) offer other directions for weak signals. Neither model was run here. Only the abstract was used for DELOS. No published leaderboard score is used as a baseline.

## Reproducing the measurements

In the evidence packet, run `sha256sum -c SHA256SUMS` and `python3 score.py` with Python 3.10 or later. This checks the saved records, aligns KIC IDs, re-scores periods and prints the paired counts. The output includes the matched-filter comparison, the two-pass replay, inverted controls and known planets. Individual measurements are in the JSONL files. The archive contains hashes and source code, with the FITS measurements and runtime kept on the 3090.

The private benchmark directory on the 3090 is `~/.local/state/forbit-research/20261212-reserve`. The input directories hold hard links to verified stitched prefixes, about 317 MB across the two groups. The reference environment is separate from the station. To recompute in a fresh directory while retaining the original evidence, use the following on that machine.

```bash
set -e
base=$HOME/.local/state/forbit-research/20261212-reserve
cd "$base"
sha256sum -c study.sha256
sha256sum -c scientific.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=2
export PYTHONPATH="$base/source/station"
out=$(mktemp -d "$base/replay.XXXXXXXX")
py="$base/reference/bin/python"
for sample in . repeat
do
  mkdir -p "$out/$sample"
  cp "$base/$sample/targets.json" "$out/$sample/"
  ln -s "$base/$sample/inputs" "$out/$sample/inputs"
  cd "$out/$sample"
  for method in station filtered gtls
  do
    "$py" "$base/trial.py" "$method" injected inverted
  done
  "$py" "$base/recheck.py"
  "$py" "$base/matched.py"
done
cd "$out"
cp "$base"/{score.py,catalogue-inputs.json} .
"$py" "$base/catalogue.py" > catalogue.jsonl
"$py" score.py
```

On the 3090 the archived source links to the same local NVRTC and FrankenNumPy builds as the deployed station. The CUDA score histogram uses floating-point atomic additions, so a close tie can move on replay. The scripts write only to the research directory and use the station GPU lock. No artificial light curve is entered in the live archive.


## Reserve evidence

The three JSON snapshots in the packet (loaded, filled and throughput) record the queue before, at and after the initial fill. The producer checks the FITS data and publishes by atomic rename. The worker verifies SHA-256 and writes the report before removing its copy. At the first full snapshot 224 stars occupied 1,110,274,560 bytes. The later snapshot contained 223 ready stars after 32 previously hashed buffer entries had been processed with matching digests. The reserve deliberately slowed initial screening and does not increase long-term archive bandwidth. The replay log records a further check of a real randomly selected audit. The source snapshots were taken before final dashboard status wording and constant consolidation, which did not change the search math.
