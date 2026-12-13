use super::*;
use f_suite_ui::clipped;
use ftui::{Style, Widget, render::cell::Cell, widgets::paragraph::Paragraph};
use unicode_width::UnicodeWidthStr;

fn paint(f: &mut Frame, r: Rect, c: ftui::PackedRgba) {
    f.buffer.fill(r, Cell::from_char(' ').with_bg(c));
}
fn text(f: &mut Frame, x: u16, y: u16, w: u16, s: &str, style: Style) {
    if x >= f.width() || y >= f.height() || w == 0 {
        return;
    }
    let w = w.min(f.width() - x);
    Paragraph::new(clipped(s, w as usize))
        .style(style)
        .render(Rect::new(x, y, w, 1), f);
}
fn button(a: &Desk, f: &mut Frame, x: u16, y: u16, s: &str, c: char, style: Style) -> u16 {
    let w = s.width() as u16;
    if x + w > f.width() {
        return x;
    }
    text(f, x, y, w, s, style);
    a.hits
        .borrow_mut()
        .push((Rect::new(x, y, w, 1), Action::Key(K::Char(c))));
    x + w + 3
}
fn num(v: &V, n: usize) -> String {
    v.as_f64().map_or("—".to_string(), |x| format!("{x:.n$}"))
}
fn stage(a: &Desk, r: &Run) -> String {
    match a.marks.get(&r.id).map(String::as_str) {
        Some("Follow up") => "★ Follow up".into(),
        Some("Reviewed") => "✓ Reviewed".into(),
        _ => label(&r.result()["status"]).to_owned(),
    }
}
type Lines = Vec<(String, bool)>;
fn normal(out: &mut Lines, s: impl Into<String>) {
    out.push((s.into(), false))
}
fn title(out: &mut Lines, s: impl Into<String>) {
    out.push((s.into(), true))
}
fn events(v: &V) -> String {
    format!(
        "{:>3}/{:<3} dips   {:>6} ± {:<4} ppm   S/N {:>5}",
        num(&v["positive"], 0),
        num(&v["n"], 0),
        num(&v["depth"], 0),
        num(&v["error"], 0),
        num(&v["snr"], 1)
    )
}
fn fold(r: &V, out: &mut Lines, w: usize) {
    let a = array(&r["early_plot"]);
    let b = array(&r["late_plot"]);
    if a.is_empty() {
        return;
    }
    let (lo, hi) = a
        .iter()
        .chain(b)
        .filter_map(|v| v.as_f64())
        .fold((0.0_f64, 0.0_f64), |(l, h), v| (l.min(v), h.max(v)));
    let width = w.saturating_sub(9).clamp(12, 96).min(a.len());
    let mut chart = vec![vec![' '; width]; 7];
    let row = |v: f64| ((hi - v) * 6. / (hi - lo).max(1.)).round() as usize;
    chart[row(0.)].fill('─');
    for (series, c) in [(a, '·'), (b, '●')] {
        for (i, v) in series.iter().enumerate() {
            if let Some(value) = v.as_f64() {
                let col = i * width / series.len();
                let cell = &mut chart[row(value)][col];
                *cell = if *cell == '·' && c == '●' {
                    '◆'
                } else {
                    c
                };
            }
        }
    }
    for (i, line) in chart.iter().enumerate() {
        let key = if i == 0 {
            format!("{hi:+.0}")
        } else if i == 6 {
            format!("{lo:+.0}")
        } else if row(0.) == i {
            "0".into()
        } else {
            String::new()
        };
        normal(
            out,
            format!("{key:>7} │{}", line.iter().collect::<String>()),
        );
    }
    normal(
        out,
        format!(
            "         −2{:^width$}+2",
            "midpoint",
            width = width.saturating_sub(4)
        ),
    );
}
fn kepler(v: &V, out: &mut Lines, w: usize) {
    if v["period"].is_null() {
        title(out, "No reliable search window");
        normal(
            out,
            format!(
                "{} clean samples from {} measurements",
                v["points"], v["input_points"]
            ),
        );
        normal(
            out,
            format!(
                "Q0–11  {}     Q12–17  {}",
                v["training_points"], v["held_points"]
            ),
        );
        normal(out, "Each part needs 800 samples. Early span ≥100 d.");
        normal(
            out,
            "Coverage is incomplete. This is not a negative result.",
        );
        return;
    }
    title(
        out,
        format!(
            "{} d   ·   {} h wide   ·   BKJD {}",
            num(&v["period"], 6),
            num(&v["hours"], 2),
            num(&v["epoch"], 4)
        ),
    );
    normal(out, "");
    normal(out, format!("Q0–11   {}", events(&v["training"])));
    normal(out, format!("Q12–17  {}", events(&v["holdout"])));
    normal(out, "");
    title(out, "Flux change in ppm   · early   ● later   ◆ both");
    fold(v, out, w);
    normal(out, "Time from center in transit durations");
    normal(out, "");
    normal(
        out,
        format!(
            "Odd/even Δ  {} σ    Secondary S/N  {}",
            num(&v["odd_even_z"], 2),
            num(&v["secondary"]["snr"], 2)
        ),
    );
    normal(
        out,
        format!(
            "Dip fraction {}%    Sine vs box Δln L   {} / {}",
            num(&v["duty_percent"], 1),
            num(&v["harmonic_early"], 1),
            num(&v["harmonic_late"], 1)
        ),
    );
    if let Some(who) = v["reported_target"].as_str() {
        title(out, format!("Previously reported by {who} · cause open"))
    }
    for m in array(&v["matches"]) {
        title(
            out,
            format!(
                "{}   {}   {} d",
                label(&m["name"]),
                label(&m["disposition"]),
                num(&m["period"], 6)
            ),
        );
    }
    for flag in array(&v["flags"]) {
        title(out, format!("• {}", label(flag)))
    }
    if v["mode"] != "observed" {
        title(out, "Modified data · control only")
    }
    normal(
        out,
        format!(
            "{} clean points   ·   {} from Q12–17",
            v["points"], v["held_points"]
        ),
    );
    normal(
        out,
        "Later quarters check the earlier period without refitting.",
    );
    normal(
        out,
        "A repeating dip still needs a source and an explanation.",
    );
}
fn motion(a: &Desk, v: &V, out: &mut Lines, w: usize) {
    let tracks = array(&v["tracks"]);
    let frames = array(&v["frames"]);
    title(
        out,
        format!(
            "{} exposures   ·   {} tracks   ·   {} unmatched",
            frames.len(),
            tracks.len(),
            v["unmatched"]
        ),
    );
    normal(
        out,
        format!(
            "Field  {}°  {}°   ·   {} JPL objects",
            num(&v["ra"], 4),
            num(&v["dec"], 4),
            v["jpl_objects"]
        ),
    );
    let Some(track) = tracks.get(a.track) else {
        normal(out, "No qualifying track found in this field.");
        return;
    };
    let m = &track["matches"][0];
    normal(out, "");
    title(
        out,
        format!(
            "← {}/{} →   {}",
            a.track + 1,
            tracks.len(),
            m["name"]
                .as_str()
                .unwrap_or("Unmatched · check other nights")
        ),
    );
    normal(
        out,
        format!(
            "East {}″/h   North {}″/h   RMS {}″",
            num(&track["east"], 2),
            num(&track["north"], 2),
            num(&track["rms"], 2)
        ),
    );
    if !m.is_null() {
        normal(
            out,
            format!(
                "JPL separation {}″   rate difference {}″/h",
                num(&m["arcsec"], 3),
                num(&m["rate_delta"], 3)
            ),
        )
    }
    normal(out, "");
    let obs = array(&track["observations"]);
    let shown = obs.len().min((w / 14).max(1));
    let mut tiles = vec![String::new(); 8];
    let symbols = [' ', ' ', ' ', '·', '░', '▒', '▓', '█'];
    for o in obs.iter().take(shown) {
        let stamp = &o["stamp"];
        for (row, line) in tiles.iter_mut().enumerate() {
            for col in 4..17 {
                let value = (stamp[row * 2 + 3][col].as_u64().unwrap_or(0)
                    + stamp[row * 2 + 4][col].as_u64().unwrap_or(0))
                    / 2;
                line.push(symbols[(value as usize / 32).min(symbols.len() - 1)]);
            }
            line.push(' ');
        }
    }
    for line in tiles {
        normal(out, line)
    }
    normal(
        out,
        "Centered image cutouts · independent brightness scales",
    );
    normal(out, "");
    title(out, "UTC midpoint    Filter    RA (°)       Dec (°)");
    for o in obs {
        let band = frames
            .get(o["frame"].as_u64().unwrap_or(0) as usize)
            .map(|f| label(&f["band"]))
            .unwrap_or("—");
        normal(
            out,
            format!(
                "{:<15} {:<9} {:<12} {}",
                label(&o["utc"]).get(11..).unwrap_or("—"),
                band,
                num(&o["ra"], 7),
                num(&o["dec"], 7)
            ),
        );
    }
    normal(out, "One night cannot establish a new orbit.");
}
fn details(a: &Desk, r: &Run, w: usize) -> Lines {
    let v = r.result();
    let mut out = Lines::new();
    if a.page == 0 {
        if v["kind"] == "Motion" {
            motion(a, v, &mut out, w)
        } else {
            kepler(v, &mut out, w)
        }
    } else if a.page == 1 {
        if v["kind"] == "Motion" {
            title(&mut out, "Linked sources · angular rates in arcsec/hour");
            normal(&mut out, "    Hits    East    North    RMS″   JPL match");
            for (i, t) in array(&v["tracks"]).iter().enumerate() {
                let l = format!(
                    "{}{:>2}  {:>3}  {:>7}  {:>7}  {:>6}   {}",
                    if i == a.track { "▌" } else { " " },
                    i + 1,
                    array(&t["observations"]).len(),
                    num(&t["east"], 2),
                    num(&t["north"], 2),
                    num(&t["rms"], 3),
                    t["matches"][0]["name"].as_str().unwrap_or("Unmatched")
                );
                out.push((l, i == a.track));
            }
            normal(&mut out, "");
            title(
                &mut out,
                "Frames · UTC Julian day, band, peaks, nonstationary",
            );
            for f in array(&v["frames"]) {
                normal(
                    &mut out,
                    format!(
                        "{}    {}    {}    {}",
                        num(&f["jd"], 7),
                        label(&f["band"]),
                        f["sources"],
                        f["moving"]
                    ),
                )
            }
        } else {
            title(&mut out, "Predicted windows · local depth in ppm");
            normal(
                &mut out,
                " Q       BKJD    Points     PSF    Aperture    Error",
            );
            for e in array(&v["events"]) {
                normal(
                    &mut out,
                    format!(
                        "{:>2}  {:>10}   {:>5}  {:>7}    {:>7}  {:>7}",
                        num(&e["quarter"], 0),
                        num(&e["bkjd"], 4),
                        num(&e["points"], 0),
                        num(&e["depth_ppm"], 0),
                        num(&e["sap_ppm"], 0),
                        num(&e["error_ppm"], 0)
                    ),
                );
            }
            if array(&v["events"]).is_empty() {
                normal(&mut out, "No windows met the coverage requirements.")
            }
        }
    } else {
        title(&mut out, "Record · SHA-256");
        normal(&mut out, &r.id);
        normal(&mut out, label(&r.data["created"]));
        normal(
            &mut out,
            format!("RA {}°   Dec {}°", num(&v["ra"], 6), num(&v["dec"], 6)),
        );
        if v["kind"] == "Kepler" {
            normal(
                &mut out,
                format!(
                    "{}   ·   pixel file KIC {}",
                    label(&v["gaia"]),
                    v["original_target"]
                ),
            );
            normal(
                &mut out,
                format!(
                    "Mode {}  ·  {} of {} samples",
                    label(&v["mode"]),
                    v["points"],
                    v["input_points"]
                ),
            );
            if !v["period"].is_null() {
                title(&mut out, "KOI + DR25 TCE · target and aliases within 60″");
                if array(&v["matches"]).is_empty() {
                    normal(
                        &mut out,
                        "No overlap here. Check other catalogs and publications.",
                    )
                }
                for m in array(&v["matches"]) {
                    normal(
                        &mut out,
                        format!(
                            "KIC {}   {}   {} d   {}″",
                            m["kic"],
                            label(&m["name"]),
                            num(&m["period"], 6),
                            num(&m["arcsec"], 1)
                        ),
                    )
                }
                normal(&mut out, "No centroid or eclipsing-binary clearance.");
            }
        } else {
            normal(&mut out, "Palomar I41 · one night · JPL two-pass check")
        }
        normal(&mut out, "");
        title(
            &mut out,
            "Input digests · v replays offline · e exports ZIP",
        );
        if let Some(inputs) = r.data["inputs"].as_object() {
            for (name, item) in inputs {
                normal(
                    &mut out,
                    format!(
                        "{name:<10} {}    {:.2} MB",
                        label(&item["sha256"]).get(..16).unwrap_or("—"),
                        item["bytes"].as_f64().unwrap_or_default() / 1e6
                    ),
                );
            }
        }
        normal(&mut out, "");
        title(&mut out, "Exact inputs, engine and report included in ZIP");
        for (k, v) in r.data["versions"].as_object().into_iter().flatten() {
            normal(&mut out, format!("{k}   {}", label(v)))
        }
        if !v["peaks"].is_null() {
            title(&mut out, "Early search peaks · period and formal S/N");
            for p in array(&v["peaks"]) {
                normal(
                    &mut out,
                    format!("{} d    {}", num(&p["days"], 6), num(&p["snr"], 2)),
                )
            }
        }
    }
    out
}
pub fn draw(a: &Desk, f: &mut Frame) {
    let (w, h) = (f.width(), f.height());
    let t = a.theme;
    a.hits.borrow_mut().clear();
    paint(f, f.area(), t.bg);
    if w < 35 || h < 10 {
        text(f, 1, 1, w, "fOrbit · enlarge to 35 × 10", t.key());
        return;
    }
    let pad = if w >= 70 { 3 } else { 1 };
    let top = if h >= 23 { 3 } else { 1 };
    let side = if w >= 96 && h >= 19 {
        (w / 4).clamp(26, 35)
    } else {
        0
    };
    let rail = top + 1;
    let bottom = h - 2;
    paint(f, Rect::new(0, 0, w, top), t.panel);
    let y = top / 2;
    text(f, pad, y, 10, "fOrbit", t.key().bg(t.panel));
    let mut x = pad + 10;
    for (i, label) in ["1 Signal", "2 Events", "3 Evidence"].iter().enumerate() {
        if x + label.len() as u16 + 9 > w {
            break;
        }
        x = button(
            a,
            f,
            x,
            y,
            label,
            (b'1' + i as u8) as char,
            if a.page == i {
                t.selection()
            } else {
                t.text().bg(t.panel)
            },
        );
    }
    button(a, f, w - pad - 6, y, "? Keys", '?', t.key().bg(t.panel));
    if a.help {
        for (i, s) in [
            "SEARCH AND REVIEW",
            "n   Next five unseen KICs from the M-star list",
            "h   Next usable ZTF night near RA 170.34°, Dec 5.07°",
            "s   Enter a Kepler ID      f   Enter a ZTF field",
            "b   Reference searches     c   Modified controls",
            "/   Filter by ID, status or asteroid name",
            "↑↓  Choose run             ←→  Choose track",
            "1–3 Views   PgUp/Dn Scroll   g/G First/last page",
            "m   Mark follow-up, reviewed, or clear",
            "v   Check hashes and repeat analysis offline",
            "e   Verify and save a local ZIP in exports/",
            "r   Reload saved runs      x   Stop active job",
            "Ctrl+K   Actions    Ctrl+T   Theme    q   Quit",
            "A repeatable signal still needs independent review.",
        ]
        .iter()
        .enumerate()
        {
            if rail + i as u16 >= bottom {
                break;
            }
            text(
                f,
                pad,
                rail + i as u16,
                w - pad,
                s,
                if i == 0 { t.key() } else { t.text() },
            );
        }
    } else {
        if side != 0 {
            paint(f, Rect::new(0, top, side, bottom - top), t.panel);
            paint(f, Rect::new(side, top, 1, bottom - top), t.rule);
            text(
                f,
                pad,
                rail,
                side - pad,
                &format!("SEARCHES   {}", a.filtered.len()),
                t.key().bg(t.panel),
            );
            let slots = ((bottom - rail - 1) / 2) as usize;
            let offset = a
                .idx
                .saturating_sub(slots / 2)
                .min(a.filtered.len().saturating_sub(slots));
            for (i, &k) in a.filtered.iter().enumerate().skip(offset).take(slots) {
                let row = rail + 2 + ((i - offset) * 2) as u16;
                if row + 1 >= bottom {
                    break;
                }
                let r = &a.runs[k];
                let selected = i == a.idx;
                let style = if selected {
                    t.selection()
                } else {
                    t.text().bg(t.panel)
                };
                if selected {
                    paint(f, Rect::new(0, row, side, 2), t.selected);
                    text(f, 0, row, 1, "▌", style)
                }
                text(f, pad, row, side - pad, label(&r.result()["title"]), style);
                text(
                    f,
                    pad,
                    row + 1,
                    side - pad,
                    &stage(a, r),
                    if selected { style } else { t.dim().bg(t.panel) },
                );
                a.hits
                    .borrow_mut()
                    .push((Rect::new(0, row, side, 2), Action::Select(i)));
            }
        }
        let bx = side + pad + u16::from(side > 0);
        let bw = w - bx - pad;
        if let Some(run) = a.current() {
            let v = run.result();
            let mark = stage(a, run);
            let info = if mark == label(&v["status"]) {
                mark
            } else {
                format!("{}  ·  {mark}", label(&v["status"]))
            };
            text(
                f,
                bx,
                rail,
                bw,
                &format!("{}   /   {info}", label(&v["title"])),
                t.key(),
            );
            text(
                f,
                bx,
                rail + 1,
                bw,
                &"─".repeat(bw as usize),
                Style::new().fg(t.rule),
            );
            let lines = details(a, run, bw as usize);
            let count = bottom.saturating_sub(rail + 2) as usize;
            a.last_scroll.set(lines.len().saturating_sub(count));
            let start = a.scroll.min(a.last_scroll.get());
            for (j, (line, bold)) in lines.iter().skip(start).take(count).enumerate() {
                text(
                    f,
                    bx,
                    rail + 2 + j as u16,
                    bw,
                    line,
                    if *bold { t.key() } else { t.text() },
                );
            }
            if count < lines.len() {
                text(
                    f,
                    w - 8,
                    rail + 1,
                    8,
                    if start + count < lines.len() {
                        " PgDn ↓"
                    } else {
                        " PgUp ↑"
                    },
                    t.dim(),
                )
            }
        } else {
            text(
                f,
                bx,
                rail,
                bw,
                if a.query.is_empty() {
                    "Search the archive"
                } else {
                    "No matching runs · Esc clears filter"
                },
                t.key(),
            );
            text(
                f,
                bx,
                rail + 2,
                bw,
                "b   Recover reference signals and known asteroids",
                t.text(),
            );
            text(
                f,
                bx,
                rail + 3,
                bw,
                "n   Search the next five Kepler M stars",
                t.text(),
            );
            text(
                f,
                bx,
                rail + 4,
                bw,
                "f   Search a ZTF field for moving objects",
                t.text(),
            );
        }
    }
    let status = if let Some(c) = a.field {
        format!(
            "{}  {}▏",
            match c {
                's' => "KIC",
                'f' => "UTC YYYY-MM-DD  RA°  Dec°",
                _ => "Filter",
            },
            a.input
        )
    } else if a.help {
        "Any key returns to the current run".into()
    } else if !a.note.is_empty() {
        a.note.clone()
    } else {
        let suffix = if a.query.is_empty() {
            "".into()
        } else {
            format!(" · /{}", a.query)
        };
        format!(
            "{}/{}{}   ·   {}   ·   local review only",
            if a.current().is_some() { a.idx + 1 } else { 0 },
            a.filtered.len(),
            suffix,
            a.current().map(|r| &r.id[..12]).unwrap_or("ready")
        )
    };
    text(
        f,
        pad,
        bottom,
        w - pad,
        &status,
        if a.field.is_some() || a.job.is_some() {
            t.key()
        } else {
            t.dim()
        },
    );
    paint(f, Rect::new(0, h - 1, w, 1), t.panel);
    if a.field.is_some() {
        text(
            f,
            pad,
            h - 1,
            w - pad,
            if !a.note.is_empty() {
                &a.note
            } else if a.field == Some('f') {
                "Example  2021-03-05 170.39 5.08   Enter run  Esc cancel"
            } else {
                "Enter accept    Esc cancel"
            },
            t.key().bg(t.panel),
        );
    } else {
        let mut x = pad;
        for (c, s) in [
            ('+', "+ Actions"),
            ('h', "h Hunt"),
            ('n', "n Next 5"),
            ('v', "v Verify"),
            ('e', "e Export"),
            ('m', "m Mark"),
            ('/', "/ Filter"),
            ('s', "s KIC"),
            ('f', "f Field"),
            ('q', "q Quit"),
        ] {
            if x + s.len() as u16 > w {
                break;
            }
            x = button(a, f, x, h - 1, s, c, t.key().bg(t.panel));
        }
    }
}
