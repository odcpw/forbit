# fOrbit research 07 · Can the search find both periods on its own?

**15 December 2026.** The fresh blind trial failed. Masking the first dip helped recover more planted pairs, but too many single signals and simulated eclipsing binaries triggered a second-period alert. The live survey keeps its existing search and review rules. No astronomical discovery is claimed.

| Study | What we measured | Decision |
|---|---|---|
| [Blind K2 search](transit/README.md) | The RTX 3090 searched 4,200 anonymous light curves from 1,050 backgrounds. Clean recoveries rose from 559 to 595. Hosts with control alerts rose from 138 to 192. | The guarded fit failed the gain test and exceeded the 12-host review limit. Every campaign omission failed the combined test. |
| [Source and orbit inference](physical/README.md) | On six known systems, 121 later ground timings agreed within ten minutes with both the fitted period and half that period. A joint model held 111 of 192 synthetic cases and classified the other 81 correctly. | Positive timings leave the half-period ambiguity. The joint classifications used simulated images and velocities. Real joint attribution remains unvalidated. |
| [Moving objects](motion/README.md) | New Pan-STARRS images covered 13 fields and 26 dates. Only six fields supported a matched search. Curved paths recovered 15 faint and 22 bright injections versus 14 and 24 for straight paths. Both methods accepted eight of 56 swapped-night controls. | The repeated draws share fields. There is no convincing gain. A third night could test whether the two apparent tracks belong together. |
| [Independent CoRoT kit](replication/README.md) | A separate operator can acquire light curves, commit a sample, score anonymous cases and verify the result. The offline demo reproduced 2,100 synthetic decisions. | The kit addresses the earlier fixed-period experiment. Independent observational replication remains open. |

The [previous CoRoT experiment](../round-six/README.md) supplied both orbital clocks and tested the measurement step. This round changed the telescope, search task and controls. It cannot isolate the effect of each change. It establishes that the proposed K2 pipeline did not meet its own predeclared conditions. Comparing one-period, binary and two-period explanations on observations held back in time is a better next test than excluding all pairs near a 2:1 period ratio.

## Check the evidence

Use a full checkout and the [scientific Python environment](../round-four/README.md). Run from the repository root. The offline demo needs about 1 GiB of temporary space.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI research/round-seven/transit/outcome.py
python -BI research/round-seven/transit/diagnostics.py
python -BI research/round-seven/physical/development.py | cmp - research/round-seven/physical/demo.json
python -BI research/round-six/transit/validate.py
python -BI research/round-seven/replication/kit.py demo
```

The public record includes anonymous K2 votes, planted answers, method hashes and the two commitments made before the answers were opened. The GPU replay regenerated all 4,200 cases and reproduced the sealed decisions. The ground, motion and synthetic checks also reproduced on the station. Repeating a computation on the same sample adds no independent evidence. Full observational replay requires private archives. Each study explains the inputs and limitations.
