"""Check science-pixel coverage from TESScut FITS headers before opening any light curves."""

import io
from pathlib import Path
import sys

from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from capture import encode, require, unpack

# One-based full-frame bounds, TESS Instrument Handbook section 4.
X_LIMITS = (45, 2092)
Y_LIMITS = (1, 2048)


def check_header(h):
    """Return the physical footprint of a rectangular TESS FLUX column."""
    require(h["TELESCOP"] == "TESS", "not TESS")
    [column] = [i for i in range(1, h["TFIELDS"] + 1) if h[f"TTYPE{i}"] == "FLUX"]
    dims = h[f"TDIM{column}"]
    width, height = map(int, dims.strip("()").split(","))
    require(min(width, height) > 0, "stamp dimensions")
    axes = []
    for dim, name, length, lower, upper in [
        (1, "RAWX", width, *X_LIMITS),
        (2, "RAWY", height, *Y_LIMITS),
    ]:

        def key(tag):
            return h[f"{dim}{tag}{column}P"]

        require(
            key("CTY") == name
            and key("CUN") == "PIXEL"
            and key("CRP") == 1
            and key("CDL") == 1,
            "unexpected physical WCS",
        )
        lo = int(key("CRV"))
        require(lo == key("CRV"), "fractional column or row")
        hi = lo + length - 1
        axes.append((lo, hi, max(0, min(hi, upper) - max(lo, lower) + 1)))
    return dict(
        columns=axes[0][:2],
        rows=axes[1][:2],
        imaging_pixels=axes[0][2] * axes[1][2],
        full_imaging=axes[0][2] * axes[1][2] == width * height,
    )


def inspect(filename):
    # Astropy reads only headers. No TIME, QUALITY or FLUX access is required.
    raw = unpack(filename.read_bytes())
    with fits.open(io.BytesIO(raw), memmap=False) as f:
        return dict(name=filename.name, **check_header(f[1].header))


if __name__ == "__main__":
    if not sys.argv[1:]:
        raise SystemExit("footprint.py TESScut.zip [...]")
    stamps = [inspect(Path(filename)) for filename in sys.argv[1:]]
    sys.stdout.buffer.write(encode(stamps))
    if not all(s["full_imaging"] for s in stamps):
        raise SystemExit(1)
