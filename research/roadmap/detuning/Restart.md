# Technical interruption before any predictions were released

18 December 2026 UTC. The first scoring attempt at
[f6ee4d8](https://github.com/odcpw/forbit/commit/f6ee4d898ea0daeb6d11510623a39382d35bd49a)
stopped after logging progress through 128 slots. There was no completed
forecast, decision digest or cost file. No predictions or labels were
examined. The input files, their assignments and all decision rules
remain frozen. The elapsed time in the cost record covers the complete
second run only.

NumPy 2.5.5 returns an integer array from a weighted `bincount` with
empty indices. In [Events.fit](../joint17/model.py) this causes
`np.divide` to reject the integer output buffer for the timing projection,
even when there are no coefficients to compute. This is reproducible
using four observations at days 1 to 4, a period of 80 days, epoch
zero, duration 0.1 days and divisor two. No observation falls in a
retained event.

The [restart entry point](restart.py) applies the same rule for both
policies. With zero retained events return the existing insufficient
support result immediately. The number of usable anchors is bounded by
the number of retained events, so it cannot reach the required two.
The intervening count cannot reach three either. All nonempty fits
use the original routine without changes. No trial is removed and no
fallback clock is added.

The [protocol](Protocol.md) allowed restarting with identical code.
Adding this guard deviates from that clause. Publish the adapter and
its [hashes](restart.json) against the existing [assignment receipt](receipt.json)
before restarting the entire packet. Retire the sample after one reveal.
It can inform research but cannot authorize a production change.
