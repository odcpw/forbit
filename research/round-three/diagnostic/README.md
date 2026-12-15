# How one planted dip changed the fit of another

**Post-reveal diagnostic.** The [locked CoRoT trial](../blind/Protocol.md) failed both stress gates. This analysis uses its revealed seed to separate a measurement effect from lost coverage. It leaves the decisions and thresholds intact.

For each proposed secondary cycle we fit the same CoRoT timestamps three times, using the observed flux, the flux with a primary dip planted and the flux with both dips planted. The second fit minus the first gives the primary's contribution to the apparent secondary depth. The third minus the second measures response to the planted secondary. We pair by host and cycle before comparing masks. Positive bias deepens the apparent dip. Negative bias weakens it.

## Why both stress groups scored zero

| Engineered gaps | Original | Nominal mask | Wider mask |
|---|---:|---:|---:|
| Estimable events | 235 | 170 | 170 |
| Hosts with any estimable event | 114 | 100 | 100 |
| Hosts with at least three | 37 | 17 | 17 |
| Also spanning both halves | 25 | 9 | 9 |
| Also passing the primary check | 15 | 5 | 5 |

Only 15 of 183 hosts could clear the original coverage and primary requirements. The trial required at least 20 baseline single-source errors and 30 baseline pair detections. Neither was attainable. The lone pair with original secondary score ≥5 had all three usable cycles in the later half. Zero acceptances leave the correction's effect on false alarms unresolved.

Across the 235 events, the primary increased 180 fitted depths. The 65 lost events all had positive bias. **On the same 170 retained events**, 115 had positive bias before masking. The mean contribution across the 170 fell from +1,986.59 parts per million (ppm) to zero with either mask. The fitted secondary increment was unchanged there.

## The tradeoff on ordinary sampling

Of 3,553 events, the primary weakened 341 apparent dips. The nominal mask retained 3,485 events and the wider mask retained 3,429. Among the 3,429 shared cycles, 36 still showed primary bias after nominal masking and none after wider masking. The wider mask also changed the planted secondary's fitted contribution on 246 cycles, by up to 516.36 ppm. The 113 accepted pairs stayed the same.

The extra one-cadence margin covers the simulated timing error of at most 0.9 cadence by construction. Real timing drift or broader wings may exceed it. Event counts share hosts. The [summary](summary.json) includes field counts, event and equal-host means, lost events and paired response changes. Effects within 0.0001 ppm are numerically negligible for sign counts. No promotion follows.

## Offline replay

Use the exact [recorded runtime](../blind/result/spec.json) and the 192 unmodified CoRoT FITS files listed in [sources.json](../blind/sources.json). From this directory run

```sh
COROT_CACHE=/path/to/cached/fits python -I paired.py --check
```

Omit `--check` to print the summary. The script validates the trial seals, software, telescope file hashes and neighbour exclusions. It regenerates all 732 observation matrices in memory and replays all decisions. It needs no hidden files or network connection.
