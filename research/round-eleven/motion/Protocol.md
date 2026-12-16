# Does third-night flux integration transfer to fresh fields?

**16 December 2026. Prospective development comparison.** We froze the [Round 10 models](../../round-ten/motion/README.md) before this search. The original result came from one southern field. This test uses new northern [PS1 warp images](https://ps1images.stsci.edu/cgi-bin/ps1filenames.py) and independent trajectories. The simulator and evaluator share custody. The experiment cannot promote a detector or estimate the prevalence of new objects.

## Selection before flux scoring

- Draw 640 positions uniformly in right ascension and sine of declination within 15° to 65° north, with ecliptic latitude above 12.5°. Exclude previous stellar positions within 0.5°, previous motion positions within 1.5°, previous motion dates, and any new positions within 1.2° of one another. The private mask includes the earlier study proposals and the updated survey history. Commit the mask and seed digests.
- Require three nights with three or four candidate exposures each. Allow at most nine days between the first two nights, 21 more to the third and 28 overall. Rank by total span plus 1.25 times the ratio of the second gap to the first, minus two for each four-exposure night. Select at most one sequence per field and never reuse a date across fields.
- Center the path on the skycell and also allow declination offsets of +0.09° then −0.09° for detector gaps. Require every resulting center to lie within 0.19° of the skycell center, at least 0.2° from the stellar mask, 1.1° from previous motion sites and 0.65° from other selected fields. Use the first geometrically feasible center, then the next only if a night failed image quality. Stop further passes after at least six fields have three valid triplets or the fallback list is exhausted. Reserve at most 2,200 MiB including skipped exposures.
- Apply the existing [image quality rules](../../round-seven/motion/reduction.py) and [binary coverage planner](../../round-nine/motion/coverage_map.py). Choose the cell with the highest predicted three-night support from mask geometry, before injecting or scoring any flux. Retain every assigned field even if its predicted coverage is zero. Report selection and reduction losses.

## Comparison

For each assigned field, generate 32 paired draws using the original orbit prior and independent deterministic seeds derived from the committed private seed. Use the original brightness levels eight and five. Reuse each bright track on the first two nights for a disappearance control. For a crossing control replace it with another bound track from night two that intersects the first on that night. Run one unmodified control per field.

The three methods share the same early search. Run all forecasts in a field before revealing third-night flux to the scoring function. Hold the orbital grid, astrometric refit, quadrature, flux model, thresholds and one-arcsecond position tolerance fixed. Unavailable coverage counts as a miss for recovery. A control with no testable forecast cannot be called a rejection by the third-night test.

The primary comparison is the difference in correctly located **bright recoveries** between integrated flux and the original grid across all assigned fields. Correct localization requires a valid planted track and a position within one arcsecond throughout all nine exposures. Also compare against the refined point forecast, inspect faint recovery and count accepted mislocations, unobserved truth and false continuations separately. Report field-level gains and losses and the range of net gains after omitting one field. The draws share pixels within each field. Do not treat them as independent draws of sky conditions.

The plan, scorer and input digests must precede the first injection. Distinguish transfer of a method from validation under independent custody. Publish anonymous votes and a local recount. Keep target positions, image identifiers, seed and archive private.
