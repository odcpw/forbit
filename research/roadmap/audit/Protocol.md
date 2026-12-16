# 17 · Does a sampled audit reproduce recorded workload?

This is a retrospective check on the working Kepler survey. Earlier aggregate
counts and the database schema were already inspected. No detector, physical
label, threshold or publication decision is being validated. Use the latest
retained screen per star from one read transaction, restricting creation to
strictly before 2026-12-16 08:33 UTC. Later overwritten screens cannot be
recovered from this table. Report the actual time of downstream ascertainment.

**Census.** Verify screen digests and trace every queued science and random
negative control to a CPU record by its explicit parent digest. Count
recorded primary searches, masked retries and selections, extended searches
and clear extended fits, queued work, CPU reviews, pixel and TESS measurements,
lab dispositions, blockers and manual decisions separately where present.
Absences, missing links, earlier versions and incomplete jobs remain visible.
Do not classify an unresolved star as a false positive. Keep the existing
negative-control queue separate from the sampling experiment.

**Sampling experiment.** Assess the feasibility of later auditing fewer
records using the full census as a check. Take all queued screens and
all recorded primary signal-to-noise ratios of at least 20. Divide the rest by
survey program and primary ratio below 8, [8, 12), [12, 20), or unavailable.
For each category separate a geographic check set (integer declination
modulo 3 equals zero) from the rest. Census any missing positions.
Within each stratum sample sky cells of half a degree in each coordinate
uniformly without replacement. Include every stratum member in each selected
cell. Take 10% rounded up, at least two cells or all if smaller. Cells sharing
a location across strata have independent draws. These are sampling units
within strata. A declination band is no guarantee of detector independence.

Use seed `7459bafd55ff7625a5f99bed73a26d78` for the first draw and then
1,000 additional draws. For cell totals y, N cells and n selected use
N mean(y) and variance N²(1 − n/N) s²/n, zero variance for census strata.
Sum across strata. Check mean error and observed coverage of nominal
95% normal intervals against the census for **recorded masked retries,
extended searches and clear extended fits**, separately in both regions.
Also report screen counts as a check on weighting. Coverage below 93% for
any workload endpoint in the geographic check set rules out scaling this
interval procedure. Passing would warrant only another workload study.
Rare zero-variance misses count as misses. The repeated draws estimate
behavior under this design on the same finite population.

**Limits.** This does not measure rate of real discoveries, completeness or
error per target. The required full-search study also needs externally
labelled impostors and sensitivity controls carried through every stage,
with independent data for confirmation. No blind observations are used here.
