"""Compact private diagnostic drawn only from pinned Kepler measurements."""

import math
import subprocess
from functools import lru_cache
from xml.sax.saxutils import escape

import numpy as np

from common import DATA, fb


def diagram(doc):
    if doc["program"] != "Kepler":
        raise ValueError("Kepler report required")
    e = doc["evidence"]
    r = fb.read(fb.resolve(e["run"]))["result"]
    if doc["target"] != f"KIC {r['kic']}":
        raise ValueError("Wrong target")
    f = e["prefilter"]
    if f["pixels"]:
        px = fb.read(DATA / (f["pixels"] + ".json"))
        if px["kind"] != "pixel" or px["run"] != e["run"]:
            raise ValueError("Wrong difference image")
        px = px["result"]
        stamps = [
            q
            for q in px.get("quarters") or [px]
            if q.get("difference") and q.get("covered")
        ][:4]
    else:
        stamps = []
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="808" viewBox="0 0 1280 808"><rect width="1280" height="808" fill="#081624"/>'
    ]
    add = parts.append

    def label(x, y, text, size=20, color="#dcf0ff", anchor="start"):
        add(
            f'<text font-family="DejaVu Sans" x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}">{escape(str(text))}</text>'
        )

    mint = "#55edcd"
    amber = "#ffc574"
    label(46, 52, doc["target"], 34)
    label(
        1230, 48, "fOrbit   /   Kepler     ·     candidate diagnostics", 21, mint, "end"
    )
    depth = e["statistics"]["depth"]
    label(
        46,
        91,
        f"{r['period']:.7f} d     ·     BKJD {r['epoch']:.5f}     ·     box width {r['hours']:.2f} h     ·     {depth['depth']:,.0f} ± {depth['error']:,.0f} ppm",
    )
    label(46, 132, "Relative flux  /  ppm", 17)
    plots = [(r["early_plot"], mint, "Early"), (r["late_plot"], amber, "Late")]
    vals = [x for points, _, _ in plots for x in points if x is not None] + [0]
    high = max(vals)
    low = min(vals)
    pad = max(1, (high - low) * 0.08)

    def y(v):
        return 154 + 196 * (high - v + pad) / (high - low + 2 * pad)

    for v in np.linspace(low, high, 4):
        add(f'<path d="M144 {y(v)} H1212" stroke="#254154"/>')
        label(130, y(v) + 5, f"{v:,.0f}", 16, anchor="end")
    for j in range(5):
        x = 144 + j * 267
        label(x, 381, f"{(j - 2) * r['hours']:.2f}", 17, anchor="middle")
    label(678, 411, "Hours from predicted mid-transit", 18, anchor="middle")
    for j, (points, color, title) in enumerate(plots):
        label(1053 + j * 100, 132, title, 18, color)
        last = None
        for i, v in enumerate(points):
            if v is None:
                last = None
                continue
            x = 144 + (i + 0.5) * 1068 / len(points)
            if last:
                add(
                    f'<path d="M{last[0]} {last[1]} L{x} {y(v)}" stroke="{color}" stroke-width="2"/>'
                )
            add(f'<circle cx="{x}" cy="{y(v)}" r="3.5" fill="{color}"/>')
            last = x, y(v)
    label(46, 461, "Difference images   ·   brighter pixels show larger flux loss", 19)
    label(910, 461, "+ target", 18, mint)
    label(1040, 461, "○ centroid", 18, amber)
    if not stamps:
        label(46, 575, "No covered pixel image available")
    for j, q in enumerate(stamps):
        a = np.array(q["difference"], dtype=float)
        h, w = a.shape
        scale = min(244 / w, 188 / h)
        left = 183 + j * 302 - w * scale / 2
        top = 485 + (188 - h * scale) / 2
        a = a / np.maximum(1e-9, np.nanmax(np.abs(a)))
        for (row, col), v in np.ndenumerate(a):
            if not math.isfinite(v):
                continue
            z = int(110 + 108 * v)
            add(
                f'<rect x="{left + col * scale}" y="{top + (h - row - 1) * scale}" width="{scale}" height="{scale}" fill="rgb({z},{z + 15},{z + 28})"/>'
            )
        for name in ("target", "centroid"):
            if not q.get(name):
                continue
            x, y0 = q[name]
            x = left + (x + 0.5) * scale
            y0 = top + (h - 0.5 - y0) * scale
            if name == "target":
                add(
                    f'<path d="M{x - 12} {y0}h24M{x} {y0 - 12}v24" stroke="{mint}" stroke-width="4"/>'
                )
            else:
                add(
                    f'<circle cx="{x}" cy="{y0}" r="11" fill="none" stroke="{amber}" stroke-width="3"/>'
                )
        offset = f"{q['offset']:.2f}″" if q.get("offset") is not None else "no offset"
        label(183 + j * 302, 709, f"Q{q['quarter']}    {offset}", 19, anchor="middle")
    label(
        46,
        770,
        "KBONUS-BKG    /    run "
        + e["run"][:16]
        + "    ·    Independent scale per image    ·    Unconfirmed",
        17,
        "#aac0d1",
    )
    return "".join(parts) + "</svg>"


@lru_cache(maxsize=24)
def png(digest):
    doc = fb.read(DATA / "lab" / (digest + ".json"))
    return subprocess.run(
        ["rsvg-convert"],
        input=diagram(doc).encode(),
        capture_output=True,
        timeout=15,
        check=True,
    ).stdout
