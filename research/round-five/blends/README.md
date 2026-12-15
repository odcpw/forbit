# TESS event difference images

These are real images of changes in light measured by TESS. They can help test **where** a dip occurred. Neither a catalogue classification nor a second sector independently establishes its source.

The [ExoMiner++ labelled TCE catalogue](https://doi.org/10.5281/zenodo.15466293) supplies the detection number, TIC identifier, period, epoch and reference group through sector 67. NEB denotes a nearby eclipsing binary, EB an eclipsing binary and KP/CP a known or confirmed planet. See [the catalogue paper](https://doi.org/10.3847/1538-3881/ae03a4) for label provenance. These classifications may draw on the same pixels we want to study. They are sampling strata only. Keep the catalogue, references, original file names, XML diagnostics and identifiers away from any blind detector.

1. Require a unique group among the four retained labels for each TIC. Order hosts by a salted hash, take at most 162 NEB, 192 EB and 220 KP/CP hosts, and prefer the longest available sector range per host with a unique product. Read [MAST download lists](https://archive.stsci.edu/tess/bulk_downloads.html) as text only. Freeze the roster, catalogue hash and product list hashes. No ranking by machine score, signal strength or estimated depth.
2. Hold out every earlier reserved TIC. Retrieve one SPOC validation XML per remaining host and check the product is real, coordinates are valid, the TIC and event agree, periods match within 0.02% and epochs agree modulo the period to within 2% of a cycle. Record unavailable and mismatched products. Never substitute another event after inspection.
3. Require at least two different sectors. Each must contain both in-event and out-of-event cadences and at least nine distinct pixels with finite mean flux differences and positive finite uncertainties. No significance cut is applied. A change of camera or CCD is a useful coverage diagnostic. Establishing independent orientation requires the actual focal-plane geometry.
4. The [combined audit](../audit.py) then excludes prior fields, nearby velocity hosts and nearby event scenes. A TIC and position match to a velocity host is reported separately. This identifies a possible cross-instrument check. The measured orbit still needs to be associated with the event in the image.

During initial retrieval 27 products were cached before we located a separate TESS reservation. We isolated those products, excluded all 104 overlapping TICs, and restarted from the same frozen selection. The initial checks included pixel availability. Treat those overlaps as exposed to this acquisition step in any future blind design. No event model or detection outcome was evaluated. Two large XML files were recovered by increasing the transport limit to 24 MB. The event checks were unchanged.

## Replay

Create the private station snapshot described [one directory up](../README.md) first. From this directory run

```sh
python -BI collect.py --root "$PRIVATE/blends"
python -BI collect.py --root "$PRIVATE/blends" --offline
```

The offline pass recomputes selection and coverage, checks all saved product hashes, and preserves the recorded status of unsuccessful requests. It cannot confirm whether an archive has since restored a missing file. Keep private inputs and hashes together, separate from the code.
