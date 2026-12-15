"""Anonymized coverage maps with no image fluxes, dates or target coordinates."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coverage_map import PLAN_N, SITES, read, sha

COLORS = [
    "#102435",
    "#163d54",
    "#185568",
    "#1a6e79",
    "#218686",
    "#33a08e",
    "#54b893",
    "#8bce9a",
    "#c3e49c",
    "#fdf4ac",
]


def render(data, summary):
    assert len(data["maps"]) == len(summary["fields_with_visits"])
    height = 187 + len(data["maps"]) * 288
    width = 780
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" font-family="DejaVu Sans, sans-serif">',
        "<title>Three-night coverage of simulated Pan-STARRS orbits</title>",
        '<rect width="100%" height="100%" fill="#081421"/>',
    ]

    def text(x, y, msg, size=13, fill="#a9c1d0", weight=400):
        out.append(
            f'<text x="{x}" y="{y}" fill="{fill}" font-size="{size}" font-weight="{weight}">{msg}</text>'
        )

    def offset(k):
        return np.round(SITES[k] * [1, -1] + 108).astype(int)

    text(30, 37, "Where can we see the whole orbit segment?", 23, "white", 700)
    text(
        30,
        62,
        "Each square samples one 4″ × 4″ search cell. Centers are spaced by 6″. North is up and east is right.",
    )
    text(30, 91, "Fraction of 256 planning trajectories visible", 13, "#c1d4df")
    text(354, 91, "0%")
    for j, color in enumerate(COLORS):
        out.append(
            f'<rect x="{384 + 22 * j}" y="78" width="22" height="14" fill="{color}"/>'
        )
    text(614, 91, "100%")
    text(30, 127, "Nights 1 + 2", 16, "white", 700)
    text(286, 127, "Nights 1 + 2 + 3", 16, "white", 700)
    text(545, 127, "All nights on new draws", 15, "white", 700)
    for k, ((i, left, right), info) in enumerate(
        zip(data["maps"], summary["fields_with_visits"], strict=True)
    ):
        y = 145 + k * 288
        for column, (values, idx) in enumerate(((left, 1), (right, 2))):
            x = 30 + column * 256
            out.append(f'<g transform="translate({x},{y})">')
            paths = [[] for _ in COLORS]
            for j, count in enumerate(values):
                a, b = offset(j)
                paths[min(9, int(10 * count / PLAN_N))].append(f"M{a} {b}h6v6h-6z")
            for code, p in zip(COLORS, paths, strict=True):
                if p:
                    out.append('<path fill="' + code + '" d="' + "".join(p) + '"/>')
            a, b = offset(data["assignments"][i]["cells"][idx]) + 3
            for color, w in (("#040d19", 5), ("#ff81e4", 2)):
                out.append(
                    f'<circle cx="{a}" cy="{b}" r="7" fill="none" stroke="{color}" stroke-width="{w}"/>'
                )
            out.append("</g>")
        text(545, y + 23, f"Field {k + 1:02d}", 19, "#ffffff", 700)
        for j, (key, label) in enumerate(
            (
                ("central", "Center"),
                ("early", "Two-night site"),
                ("complete", "Three-night site"),
            )
        ):
            z = y + 55 + j * 47
            value = info["covered"][key] / summary["held_draws_per_field"]
            text(545, z, label, 13, "#e1e8ee")
            text(689, z, f"{value:.1%}", 13, "#e1e8ee", 700)
            out.append(
                f'<rect x="545" y="{z + 8}" width="189" height="7" fill="#233d51"/>'
            )
            out.append(
                f'<rect x="545" y="{z + 8}" width="{round(value * 189)}" height="7" fill="#55d0c2"/>'
            )
        text(
            545,
            y + 200,
            f"{summary['held_draws_per_field']:,} fresh draws per site",
            12,
        )
        text(545, y + 222, "Geometric coverage only", 12)
        text(
            30,
            y + 251,
            "The circle marks the best site for the nights shown. The bars test each choice on all three nights.",
            13,
            "#c1d4df",
        )
    text(
        30,
        height - 18,
        f"{len(data['maps'])} of {summary['fields']} planned fields had three usable visits. Missing fields count as zero coverage.",
        12,
    )
    out.append("</svg>")
    return "\n".join(out)


if __name__ == "__main__":
    p = Path(sys.argv[1]) / "cells.json"
    summary = read(Path(__file__).resolve().parent / "coverage.json")
    if sha(p.read_bytes()) != summary["assignments_sha256"]:
        raise ValueError("site plan drift")
    print(render(read(p), summary))
