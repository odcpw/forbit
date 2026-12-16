# 05 · Can paired velocities identify the clock without eclipse timing?

This is a retrospective eligibility check on 437 previously studied Kepler
stars. Earlier summaries and some individual velocities have already been
seen. The archived input has 21 double-line counterpart records. No
unopened study data enter. No result counts as a new reference admission,
a blind comparison, a discovery or a change to an earlier classification.

Use the previously recorded sky match list. Require a single counterpart
within one arcsecond with both proper motion components, no other
candidate in the original three-arcsecond table, no shared counterpart,
no resolved or optical pair record and no match to any of the three
archived ESA orbit advisories. Use all Gaia DR4 double-line visits with
both validity flags and finite velocities. Reject duplicate transit IDs.
Group adjacent transits separated by at most 0.75 day. Require at least
nine groups. Keep exclusions and all unresolved systems in the record.

For each matched host use only velocity times, paired velocities and
group IDs for inference. In a circular model the squared difference
of the two velocities is sinusoidal at twice the orbital frequency.
Fit a floating constant, sine and cosine to the squared difference.
Both this statistic and the signed midpoint of the velocities are
unchanged by arbitrary exchanges of component labels. Give each group
equal weight. Search orbital frequencies from 0.05 to 10 cycles/day
including endpoints on an evenly spaced grid with gaps at most
1/(16 × time span) cycles/day. Retain the strongest least-squares
improvement in this band and in the nested 0.1 to 5 cycles/day band,
breaking ties in favour of lower frequency. Refine each grid peak
within one grid step, clipping to the band's limits. No catalogue
period enters a velocity fit or a search range.

Require agreement to 0.1% between the broad and narrow solutions and
between the broad solution and each of three withheld-group refits
(withhold every third group, starting at offsets 0, 1 and 2).
For each withheld group predict absolute line separation by taking the
square root of the nonnegative part of its fitted square. Compare to
the training median separation, and to fits at half and twice the
broad training period. Average absolute errors within group then equally
over groups. Require strictly smaller error than all three alternatives.
Also fit the **signed midpoint** at the same training frequency allowing
a free sine, cosine and offset. Report held error relative to a constant
median. This is a consistency check on the same spectra. Equal masses
may have no midpoint variation, so it is not a requirement.

Compare to prior periods only after saving the velocity-only predictions.
Report matches to the Kepler period or half or twice that period within
0.1%, including in the original set of 15 disagreements. No alias will
be reassigned. If the comparison cannot support the disagreements or
cover enough independent systems, stop. The measurement is limited to
the sampled phases with two detected lines, with no attempt to infer
an entire survey's performance from these systems.
