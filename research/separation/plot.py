"""Draw the four measured difference maps. Detector coordinates start at lower left."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
visits = json.loads((HERE / "field-result.json").read_bytes())["visits"]
gold, mint = "#ffbe69", "#51e4d4"
white, grey = "#f4f8ff", "#b5c7dc"
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 944" width="880" height="944" role="img" aria-labelledby="title desc">',
    '<title id="title">HAT-P-37 and a nearby eclipsing binary in two TESS visits</title>',
    '<desc id="desc">In sectors 74 and 80 the orbital harmonic follows the binary. The predicted loss of light follows HAT-P-37. Detector orientation changes between visits.</desc>',
    '<rect width="880" height="944" fill="#091321"/>',
    '<g font-family="DejaVu Sans, sans-serif">',
]


def text(x, y, msg, size=16, color=white, weight=400, anchor="start"):
    svg.append(
        f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{msg}</text>'
    )


def marker(x, y, which):
    if which == "fit":
        for color, width in (("#050d19", 6), (white, 3)):
            svg.append(
                f'<path d="M{x - 7} {y}h14 M{x} {y - 7}v14" stroke="{color}" stroke-width="{width}"/>'
            )
        return
    edge = (
        f'<circle cx="{x}" cy="{y}" r="15"'
        if which == "target"
        else f'<path d="M{x} {y - 19}l19 19 -19 19 -19 -19Z"'
    )
    for color, width in (("#091321", 6), (mint if which == "target" else gold, 3)):
        svg.append(f'{edge} fill="none" stroke="{color}" stroke-width="{width}"/>')


def panel(v, x, y, key, source, color):
    vals = v["maps"][key]
    ny, nx = v["shape"]
    step = 26
    fit = v["binary" if key == "harmonic" else "dimming"]
    for j, z in enumerate(vals):
        # Zero and negative flux changes share the background colour.
        c = (max(0, z) / max(vals)) ** 0.65
        rgb = [
            round(a + (int(color[k : k + 2], 16) - a) * c)
            for a, k in zip((21, 37, 56), (1, 3, 5), strict=True)
        ]
        fill = "#{:02x}{:02x}{:02x}".format(*tuple(rgb))
        svg.append(
            f'<rect x="{x + step * (j % nx)}" y="{y + step * (ny - 1 - j // nx)}" width="25" height="25" rx="2" fill="{fill}"/>'
        )
    for which in ("binary", "target", "fit"):
        u, w = fit["center"] if which == "fit" else v[which + "_xy"]
        marker(
            round(x + (0.5 + u) * step, 2), round(y + (ny - 0.5 - w) * step, 2), which
        )
    label = "binary" if source == "binary" else "host"
    text(
        x + 143, y + 310, f"{fit[source]:.3f} px from {label}", 16, white, 400, "middle"
    )


text(32, 45, "Two signals, two stars", 31, white, 700)
text(
    32,
    75,
    "TESS   /   HAT-P-37 field   /   11 × 11 detector pixels per image",
    17,
    grey,
)
for x, k, label in [
    (49, "target", "Gaia planet host"),
    (312, "binary", "Gaia eclipsing binary"),
    (639, "fit", "Measured centre"),
]:
    marker(x, 118, k)
    text(x + 29, 124, label, 17)
text(321, 177, "Binary oscillation", 20, gold, 700, "middle")
text(671, 177, "Predicted transit dip", 20, mint, 700, "middle")
for i, v in enumerate(visits):
    y = 196 + i * 348
    text(32, y + 121, "SECTOR", 15, grey, 700)
    text(30, y + 165, v["sector"], 40, white, 700)
    panel(v, 178, y, "harmonic", "binary", gold)
    panel(v, 528, y, "dimming", "target", mint)
text(
    32,
    899,
    "The detector rotated between visits. Each panel scales positive signal to its own peak.",
    16,
    grey,
)
text(
    32,
    924,
    "Distances measure offsets from the corresponding Gaia position, in detector pixels.",
    16,
    grey,
)
print("\n".join([*svg, "</g></svg>"]))
