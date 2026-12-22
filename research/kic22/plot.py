"""Draw the Kepler locator and independent Palomar exposure comparison."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
kepler = json.loads((HERE / "results.json").read_bytes())
ground = json.loads((HERE / "ground.json").read_bytes())["east_minus_target"]
gold, mint, muted, white = "#ffc274", "#48e5c3", "#b4c7df", "#f0f7ff"
lines = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="990" height="565" viewBox="0 0 990 565" role="img" aria-labelledby="title desc">',
    '<title id="title">The stronger dimming follows the eastern neighbour</title>',
    '<desc id="desc">Kepler localizes the lost light about 7.55 arcseconds east-northeast of KIC 4862377. ZTF shows the neighbour dimming relative to the target on 15 November 2018.</desc>',
    '<rect width="990" height="565" fill="#0b1627"/>',
    '<g font-family="DejaVu Sans, sans-serif">',
]
add = lines.append


def label(x, y, text, size=15, fill=white, weight=400, anchor="start"):
    add(
        f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{text}</text>'
    )


def line(x1, y1, x2, y2, color="#2c405b", width=1):
    add(
        f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{color}" stroke-width="{width}"/>'
    )


def dot(x, y, color, r=5):
    add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}"/>')


label(32, 45, "The dip points to a neighbouring star", 31, white, 700)
label(32, 77, "KIC 4862377   /   2.76331-day signal   /   Kepler and ZTF", 17, muted)
label(32, 126, "Kepler   ·   17 quarters", 20, mint, 700)
label(485, 126, "Palomar   ·   15 November 2018", 20, gold, 700)
label(32, 155, "Gaia positions and Kepler’s best fit", 15, muted)
label(485, 155, "Eastern neighbour minus KIC 4862377, r band", 15, muted)


def loc(x, y):
    return 230 - 16 * x, 335 - 16 * y


for step in range(-10, 11, 5):
    line(*loc(step, -7), *loc(step, 9))
for step in range(-5, 10, 5):
    line(*loc(-11, step), *loc(11, step))
for star in kepler["stars"].values():
    a, b = star["east_north"]
    if abs(a) < 11 and -7 < b < 9:
        dot(*loc(a, b), muted, 4)
dot(*loc(0, 0), gold, 7)
label(245, 365, "KIC 4862377", 15, gold, 700)
x, y = loc(*kepler["stars"]["2073477272689399552"]["east_north"])
dot(x, y, mint, 7)
label(46, 275, "Eastern neighbour", 15, mint, 700)
label(275, 212, "Bright star", 14, muted)
sx, sy = loc(*kepler["unconstrained"]["offset"])
add(
    f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="13" fill="none" stroke="white" stroke-width="2"/>'
)
line(65, 437, 145, 437, white, 2)
label(153, 442, "5″", 15)
label(251, 442, "East ←     North ↑", 15, muted)
label(32, 487, "Ring shows the fitted source of dimming.", 15)
label(32, 517, "Dots mark catalogue stars.", 15, muted)


def px(dt):
    return 712 + dt * 1.9


def py(d):
    return 325 + 700 * d


add(
    f'<rect x="{px(-46.8)}" y="185" width="{px(46.8) - px(-46.8)}" height="280" fill="#3d3328"/>'
)
for sec in [-60, 0, 60, 120]:
    line(px(sec), 185, px(sec), 465)
    label(px(sec), 486, sec, 14, muted, 400, "middle")
for val in [-0.1, 0, 0.1]:
    line(550, py(val), 940, py(val))
    label(537, py(val) + 5, f"{val:+.1f}", 14, muted, 400, "end")
for row in ground["binned"]:
    x = px(row["mid_min"])
    y = py(row["relative_mag"])
    error = row["nominal_error"] * 700
    line(x, y - error, x, y + error, gold, 1.6)
    dot(x, y, gold, 4.7)
label(565, 209, "Fainter neighbour ↓", 14, white)
label(744, 517, "Minutes from Kepler prediction", 15, white, 400, "middle")
label(485, 544, "Shading marks the predicted 1.56-hour dip.", 14, muted)
print("\n".join([*lines, "</g></svg>"]))
