# What difference could visit choice possibly make?

This supplementary diagnostic is fixed while the forecasts are being
computed, before scoring. It has no role in the decision rule. Run it
only on the **retired simulation**. It opens all affordable potential
outcomes to quantify an unattainable upper bound. No real stars are used.

Fix the physical reranker and the same submitted clocks. Let r(i,v)
be nominee i's rank with visit v. Write h(i) and l(i) for its maximum
and minimum over affordable visits. A winning key is the smallest
ordered pair (−rank, opaque identifier), as in the trial. Let G contain
correct nominations and B all others, using revealed truth.

* **Possible.** Some one-visit assignment wins precisely when
  min over G of (−h(i), id) is smaller than min over B of (−l(i), id).
* **Guaranteed.** Every assignment wins precisely when min over G of
  (−l(i), id) is smaller than min over B of (−h(i), id).

An empty minimum is positive infinity. Each host has its own spending
cap, so the extreme assignments are simultaneously feasible. Raising
all correct ranks and lowering all wrong ranks cannot turn a correct
choice into a wrong one. Reversing these directions proves the lower
bound. Shared budgets, coupled observations or a different ranker would
invalidate this argument.

The difference between possible and guaranteed is the number of
queues where visit choice can change success. The difference between
possible and the earliest score bounds the net yield of *any* selector
against the same earliest physical ranker on this sample. The oracle
knows the outcomes, and gives no achievable forecasting strategy.

For interpretation only, also compute the physical rank without any T
observation and compare it to the fixed visit choices. This diagnoses
how much of the rank change is already present with K alone. This extra
calculation cannot qualify a method for promotion.
