# 17 · What would long-period vetting have seen?

**Keep long-period vetting separate from the short-period statistics.**
The historical control route missed these confirmations. Applying today's
unchanged checks offline left 64 of 96 planted cases incomplete. The
diagnostic supplied little information about the hardest cases and
sometimes flagged a dip that remained after removing the added secondary.

## Frozen sample

The [earlier census](../controls/README.md) found 2,411 longer-period
binary controls with a matching accepted path and no review at the planted
period. That census used a cutoff of 25 days. Here we restrict the question
to a matched, accepted **extended** result on the 60–200 day injection
range. The two denominators differ.

Commit [1f43877](https://github.com/odcpw/forbit/commit/1f43877)
fixed the [design](Protocol.md), [selection](selection.py) and
[private sample hash](lock.json) before fitting the recovered curves.
We excluded two previously modelled stars from each class, then selected
48 of 1,331 eligible binary injections and 48 of 1,021 eligible planet
injections by the hash order in the design. These are simulated events
on real public Kepler measurements. Every file matched its historical
digest. All 96 fits at the archived periods reproduced the original
early and late summaries within the registered tolerance.

## Review outcomes

| Injected case | Reviewed | Flagged | Incomplete | Clear | Still flagged with only the primary added |
|---|---:|---:|---:|---:|---:|
| Binary, full occultation possible | 39 | 17 | 22 | 0 | 8 |
| Binary, partial occultation possible | 9 | 1 | 8 | 0 | 0 |
| Planet | 48 | 0 | 34 | 14 | — |

All 18 flags came from the secondary test. None came from the two-aperture
check. For each flagged binary we kept the same measured period, epoch,
duration and background, added only the primary and reran phase selection
and vetting. Eight still produced a secondary flag. The selected phase
can change, so this does not establish that the very same dip persisted.
Only ten flags disappeared under that intervention. No planet control was
flagged, but the small, selected sample and 34 incomplete checks prevent a
reliability claim.

The [current check](../../../../station/vetting.py) requires at least five
usable groups across at least two quarters in each window, separately for
each test. A passed extended screen can have only one late event. All six
sampled cases with one late event were incomplete, as were 58 of the 90
remaining cases. Requiring less support after observing the sample would
change the question. No thresholds were changed.

**Decision.** Preserve the incomplete category. Do not transfer the
short-period review rate or promote this check. The next requirement for
a coverage claim is a source of late information with measured sensitivity
that can distinguish impostors from primary-only controls. This exercise
starts after selection, reuses the recorded winning period, and does not
replay the search grid, pixel measurements or manual review. The separate
station watch and resampling paths are outside this control-route calculation.

## Recount

From this directory run `python -BI recount.py | cmp - report.json`.
The public [decisions](votes.json) contain one row per host. A twin flag
is defined only for triggered binaries. [Summary](report.json) splits
the same sample by geometry and event count.

To reproduce the private check, use the dependencies of the
[short-period study](../controls/README.md). From the original station
snapshot run `python -BI /path/to/selection.py` and keep stdout private
as `sample.json`. Only the frozen version and cutoff are used. On the
machine with the private packet, from this directory run

```sh
python -BI curves.py "$PACKET"
python -BI shadow.py "$PACKET" | cmp - votes.json
```

The first command fills missing files from the original public byte
ranges and verifies SHA-256. The second is offline. A missing observation
remains missing and a nonreproducible fit stays unresolved. The selection
digest includes private locators and physical parameters. Do not publish
the station extract or cache.
