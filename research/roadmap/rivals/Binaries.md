# Independent short-period checks

Repeat [the previous reference protocol](../lattice/Physical.md) on
the remaining sky. The [same catalogue snapshots and code](references.json)
supply 3 remaining qualifying Gaia spectroscopic orbits, 44 Gaia
eclipse periods and 24 historical Kepler eclipse periods. There were
fewer than 12 eligible spectroscopic systems. Keep the smaller sample
without relaxing the cuts.

The reference panel tests recovery of the known shorter period and
records any change in extra-dip calls. It has no independent truth for
additional sources. Keep groups separate. Use the earlier comparison
of exact, half and double periods. In particular, Gaia can adjudicate
a short period without telling us whether a photometric excess is real.
No new guard can change the chosen period.

Run the same steps as before with `binaries.py` in place of
`physical.py`. The wrapper redirects the enrollment commitment to
this study. All identities and observation files stay private.
