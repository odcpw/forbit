"""Small private replay with event images and native later light curves."""

import argparse
import os
import shutil
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fourth
import images
import secondary
from collect import filehash, load, prior, require, write


def make(root, folder):
    folder.mkdir(mode=0o700)
    images.run(root, folder)
    for name in [
        "targets.json",
        "forecasts.json",
        "fourth-receipts.json",
        "secondary/plan.json",
        "secondary/hashes.json",
    ]:
        dest = folder / name
        dest.parent.mkdir(exist_ok=True)
        shutil.copyfile(root / name, dest)
    for base, receipt in [
        ("fits", "fourth-receipts.json"),
        ("secondary/fits", "secondary/hashes.json"),
    ]:
        (folder / base).mkdir()
        receipts = load(root / receipt)
        if base == "fits":
            forecasts = load(root / "forecasts.json")
            receipts = {
                forecasts[code]["next"][2]: digest for code, digest in receipts.items()
            }
        for name, h in receipts.items():
            require(
                Path(name).name == name
                and name.endswith("_lc.fits")
                and filehash(root / base / name) == h,
                "changed data",
            )
            shutil.copyfile(root / base / name, folder / base / name)
    write(
        HERE / "packet.json",
        {
            "images": prior.digest(
                {p.name: filehash(p) for p in sorted(folder.glob("*.npz"))}
            )
        },
    )


def check(folder):
    fourth.run(folder, None, None, "verify")
    secondary.run(folder, "verify", None)
    require(
        prior.digest({p.name: filehash(p) for p in sorted(folder.glob("*.npz"))})
        == load(HERE / "packet.json")["images"],
        "different event images",
    )
    expected = load(HERE / "locations.json")
    for code, rows in expected.items():
        for i, row in enumerate(rows):
            with np.load(folder / f"{code}-{i}.npz", allow_pickle=False) as z:
                w = WCS(fits.Header.fromstring(str(z["header"])))
                actual = images.localize(
                    w,
                    *[
                        z[key]
                        for key in [
                            "base",
                            "mask",
                            "delta",
                            "refs",
                            "cycles",
                            "positions",
                            "mags",
                        ]
                    ],
                )
            require(row == actual, "different localization")
    print("Reproduced event-image positions and both later-sector checks")


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--from-archive", type=Path)
    a = p.parse_args()
    require(
        not a.folder.resolve().is_relative_to(HERE.parents[2]),
        "keep packets outside Git",
    )
    if a.from_archive:
        make(a.from_archive, a.folder)
    check(a.folder)
