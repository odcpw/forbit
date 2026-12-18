"""Generate the paired Kepler forest plot used in the repository README."""

import json
from html import escape
from math import ceil, floor
from pathlib import Path

KEY = "six_to_expanded/faint"
LABELS = {
    "lattice": "Period expansion",
    "rivals": "Competing signals",
    "uncertainty": "Timing uncertainty",
    "detuning": "Drifting eclipses",
    "geometry": "Eclipse geometry",
}


def plot(data):
    estimates = data["kepler"]
    studies = [
        (name, data["panels"][key]["effects"][KEY])
        for key, name in LABELS.items()
        if key in data["panels"]
    ]
    studies.append(("Combined", estimates[KEY]))
    bands = [
        (s.replace("-", "–") + " cycles", estimates["band/" + s])
        for s in ("2-4", "5-15", "16-32", "33-64")
    ]
    lower = 10 * floor(
        min(-1, *(r["interval"][0] * 100 for _, r in studies + bands)) / 10
    )
    upper = 10 * ceil(max(r["interval"][1] * 100 for _, r in studies + bands) / 10)

    def x(pp):
        return 350 + 530 * (pp - lower) / (upper - lower)

    lines = []
    navy, grey, green, blue = "#142a40", "#415568", "#04766c", "#284fb0"

    def text(xp, y, words, size=19, color=navy, align="start", weight=400):
        lines.append(
            f'<text x="{xp:.1f}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{align}" font-weight="{weight}">{escape(words)}</text>'
        )

    def line(x1, y1, x2, y2, color, width):
        lines.append(
            f'<path d="M{x1:.1f} {y1} L{x2:.1f} {y2}" stroke="{color}" stroke-width="{width}" stroke-linecap="round"/>'
        )

    y = 120
    text(
        32,
        46,
        "How many more faint signals did the expanded search recover?",
        29,
        weight=700,
    )
    text(
        32,
        81,
        "Kepler injections   /   Change per 100 enrolled stars with a conservative 95% interval",
        21,
        grey,
    )
    for heading, items, color in (
        ("By cohort", studies, green),
        ("By cycle count", bands, blue),
    ):
        text(32, y + 5, heading, 21, weight=700)
        text(318, y + 5, "Stars", 17, grey, "end", 600)
        text(1088, y + 5, "Gain  [95% interval]", 17, grey, "end", 600)
        for tick in range(lower, upper + 1, 10):
            text(x(tick), y + 5, f"{tick:+d}" if tick else "0", 16, grey, "middle")
        y += 18
        last = y + 44 * len(items)
        if items is studies:
            lines.append(
                f'<rect x="16" y="{last - 44}" width="1090" height="44" rx="4" fill="#e3f4f0"/>'
            )
        for tick in range(lower, upper + 1, 10):
            line(
                x(tick),
                y,
                x(tick),
                last,
                "#748899" if tick == 0 else "#d8e0e8",
                2 if tick == 0 else 1,
            )
        for label, r in items:
            mid = y + 22
            bold = 700 if label == "Combined" else 400
            text(32, mid + 7, label, 19, weight=bold)
            text(318, mid + 7, f"{r['n']:,}", 18, grey, "end", bold)
            d = r["difference"] * 100
            a, b = [p * 100 for p in r["interval"]]
            line(x(a), mid, x(b), mid, color, 3)
            for edge in (a, b):
                line(x(edge), mid - 5, x(edge), mid + 5, color, 2)
            if bold == 700:
                lines.append(
                    f'<path d="M{x(d):.1f} {mid - 10}l10 10-10 10-10-10Z" fill="{color}"/>'
                )
            else:
                lines.append(
                    f'<circle cx="{x(d):.1f}" cy="{mid}" r="6.5" fill="{color}"/>'
                )
            text(1088, mid + 7, f"{d:+.1f}  [{a:.1f}, {b:.1f}]", 18, color, "end", 600)
            y += 44
        y += 42
    text(
        32,
        y,
        "Cycle count is the number of short eclipses per long orbit. The two sections use the same stars.",
        18,
        grey,
    )
    text(
        32,
        y + 29,
        "Both searches use the same observations. The comparison precedes the later rejection checks.",
        18,
        grey,
    )
    header = f'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="{y + 50}" viewBox="0 0 1120 {y + 50}" role="img" aria-labelledby="title desc">'
    desc = " ".join(
        f"{label} {100 * r['difference']:.1f} points." for label, r in studies + bands
    )
    return "\n".join(
        [
            header,
            '<title id="title">Paired faint-signal recovery gains</title>',
            f'<desc id="desc">{escape(desc)}</desc>',
            '<rect width="100%" height="100%" fill="#fff"/>',
            '<g font-family="DejaVu Sans, sans-serif">',
            *lines,
            "</g></svg>",
        ]
    )


if __name__ == "__main__":
    print(plot(json.loads(Path(__file__).with_name("summary.json").read_bytes())))
