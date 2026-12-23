"""Render an offline atlas of the two independent harmonic amplitude maps per pair."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from footprint import X_LIMITS, Y_LIMITS


def read(filename):
    return json.loads((HERE / filename).read_text())


def heat(x):
    ramp = [(7, 18, 38), (30, 62, 128), (32, 138, 166), (80, 213, 171), (255, 240, 153)]
    t = 4 * x
    k = min(int(t), 3)
    return "#" + "".join(
        f"{round(a + (b - a) * (t - k)):02x}" for a, b in zip(ramp[k], ramp[k + 1])
    )


def stamp(visit, image, source, ceiling, bounds):
    svg = [
        '<svg viewBox="0 0 180 180" role="img" aria-label="Pixel amplitude at the Gaia frequency and harmonics">'
    ]
    for view, scale, layer in zip(("raw", "sky"), ceiling, image, strict=True):
        svg.append(f'<g class="{view}">')
        for i, row in enumerate(layer):
            for j, value in enumerate(row):
                if not (
                    X_LIMITS[0] <= bounds["columns"][0] + j <= X_LIMITS[1]
                    and Y_LIMITS[0] <= bounds["rows"][0] + i <= Y_LIMITS[1]
                ):
                    svg.append(
                        f'<path transform="translate({j * 20} {160 - i * 20})" fill="#55344b" d="M0 0H20V20H0Z"/><path transform="translate({j * 20} {160 - i * 20})" stroke="#cb858b" d="M0 20L20 0"><title>Outside imaging region</title></path>'
                    )
                    continue
                svg.append(
                    f'<rect x="{j * 20}" y="{160 - i * 20}" width="20" height="20" fill="{heat(value / (scale or 1))}"><title>{value:.4g} e⁻/s</title></rect>'
                )
        svg.append("</g>")
    for j, (x, y) in enumerate(visit["positions"]):
        shape = 'circle r="7"' if j == source else 'path d="M-6 -6L6 6M-6 6L6 -6"'
        svg.append(
            f'<g transform="translate({x * 20 + 10:.2f},{170 - 20 * y:.2f})" fill="none"><{shape} stroke="#011123" stroke-width="4"/><{shape} stroke="white" stroke-width="2"/></g>'
        )
    svg.append(
        f"</svg><figcaption>Sector {visit['sector']} · {visit['cadences']:,} exposures</figcaption>"
    )
    if bounds["imaging_pixels"] < 81:
        svg.append(
            f'<aside class="warning">{bounds["imaging_pixels"]}/81 imaging pixels</aside>'
        )
    return "<figure>" + "".join(svg) + "</figure>"


def render(maps):
    rows = read("predictions.json")["rows"]
    keys = read("key.json")
    records = read("coverage.json")["rows"]
    bounds = {r["field"]: r["visits"] for r in read("diagnostics.json")["rows"]}
    results = read("results.json")["counts"]["all"]["real_guarded"]
    print(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Where does the eclipse come from? · fOrbit</title>
<style>
body{{max-width:850px;margin:36px auto 80px;padding:0 18px;background:#081322;color:#eef6ff;font:16px/1.5 system-ui,sans-serif}}
h1{{font-size:clamp(26px,5vw,38px);letter-spacing:-.04em;line-height:1.12;margin:14px 0}}
p{{max-width:72ch;color:#b7c7dd}}small,b{{color:#73ddc4}}header small{{letter-spacing:.14em}}strong{{color:white}}
nav{{position:sticky;z-index:1;top:0;background:#081322;display:flex;align-items:center;justify-content:space-between;padding:12px 0;gap:8px;flex-wrap:wrap;font-size:14px}}
select{{font:inherit;max-width:100%;padding:5px;color:#fff;background:#122b4a;border:1px solid #54718f}}
article{{border-top:1px solid #35506c;display:grid;grid-template-columns:1fr 1fr 1.4fr;align-items:start;gap:20px;padding:25px 0;scroll-margin-top:128px}}
.raw,body.showraw .sky{{display:none}}body.showraw .raw{{display:revert}}label{{cursor:pointer}}input{{accent-color:#73ddc4}}figure{{margin:0}}svg{{display:block;width:100%}}figcaption,aside,code{{font-size:13px;color:#b9cae1}}figcaption{{margin-top:5px}}h2{{font-size:19px;margin:5px 0}}
.warning{{color:#ffbc82}}aside{{margin-top:10px}}code{{overflow-wrap:anywhere}}
@media(max-width:690px){{article{{grid-template-columns:1fr 1fr;gap:10px}}section{{grid-column:1/-1}}figcaption{{font-size:11px}}}}
</style><header><small>fOrbit &nbsp; / &nbsp; TESS × GAIA &nbsp; / &nbsp; RESEARCH</small>
<h1>Which star is eclipsing?</h1><p>For each complete pair, compare the two views as the camera turns. The <strong>yellow pixels</strong> vary most across the first four harmonics of the published binary frequency. Each view uses a shared linear scale across both visits of a pair. Switch off sky removal to see the original variation. Hatched pixels fall outside the imaging area. We found these after scoring and kept the original decisions.</p>
<p>With the stricter rule, <b>{results["right"]} of {len(rows)}</b> assignments agree with Gaia, {results["wrong"]} disagree and {results["held"]} are unresolved. The comparison uses two proposed positions. Another star could be responsible.</p></header>
<nav><span>○ &nbsp;Gaia binary &nbsp; &nbsp; × &nbsp;Neighbour</span>
<label><input type="checkbox" checked onchange="document.body.classList.toggle('showraw',!this.checked)"> Remove smooth sky</label>
<select aria-label="Jump to a field" onchange="location.hash=this.value"><option value="">Jump to a pair</option>""")
    for i, k in enumerate(keys):
        print(
            f'<option value="f{k["field"]}">{i + 1:02} · {k["separation"]:.1f}″ · {k["field"]}</option>'
        )
    print("</select></nav>")
    for i, (p, k, c) in enumerate(zip(rows, keys, records, strict=True)):
        field = p["field"]
        if k["field"] != field or c["field"] != field:
            raise ValueError("different order")
        source = k["source"]
        print(f'<article id="f{field}">')
        if field not in maps:
            print(
                f'<section style="grid-column:1/-1">Pair {i + 1} · {field} · Unresolved. Both visits were required. Only one arrived.</section></article>'
            )
            continue
        maximum = [
            max(
                v for visit_maps in maps[field] for row in visit_maps[view] for v in row
            )
            for view in [0, 1]
        ]
        for visit, image, limits in zip(
            c["visits"], maps[field], bounds[field], strict=True
        ):
            print(stamp(visit, image, source, maximum, limits))

        def vote(method):
            prediction = p["real"][method]
            return (
                "held"
                if prediction is None
                else "Gaia binary"
                if prediction == source
                else "neighbour"
            )

        diff = k["magnitude"][source] - k["magnitude"][1 - source]
        color = "" if p["real"]["guarded"] == source else "warning"
        print(f"""<section><code>{i + 1:02} / {field}</code><h2>{k["separation"]:.1f}″ apart · {c["rotation"]:.0f}° turn</h2>
Binary is {abs(diff):.2f} mag {"fainter" if diff > 0 else "brighter"} in Gaia G.<br>
Individual visits · {vote("early")} / {vote("late")}.<br>Joint fit · {vote("joint")}.<br>
<b class="{color}">Strict rule &nbsp;·&nbsp; {vote("guarded")}</b>
<aside>Peak <span class="raw">{maximum[0]:.3g}</span><span class="sky">{maximum[1]:.3g}</span> e⁻/s · {p["frequencies"][0]:.5f} cycles/day<br>Gaia DR3 {k["ids"][source]}</aside></section></article>""")
    print(
        "<p>The maps show the norm of the eight fitted sine and cosine coefficients per pixel. Sky removal subtracts a quadratic surface from each coefficient map before combining them. Even the original view has had time trends removed. Each pixel is about 21 arcseconds across. The locator uses both the strength and the phase of the variation. Reference labels come from Gaia DR3. Images come from MAST TESScut.</p></html>"
    )


if __name__ == "__main__":
    render(json.loads(Path(sys.argv[1]).read_bytes()))
