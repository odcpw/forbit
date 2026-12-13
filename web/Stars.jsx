import React, { useState, useEffect, useRef } from "react";
import {
  Bell,
  Search,
  ChevronRight,
  ChevronLeft,
  Telescope,
  Orbit,
  MapPin,
  ScanLine,
  Star,
  ChartNoAxesCombined,
  ArrowUpRight,
  Download,
  Radio,
  Check,
  Clock3,
  Crosshair,
} from "lucide-react";
import { get, fmt, stamp } from "./shared";
import "./stars.css";
import { Survey, Coverage, Forecast } from "./Survey";

const programs = {
  hidden: [
    "Hidden Worlds",
    Orbit,
    "Search again after removing catalogued transits",
  ],
  red: [
    "Red Dwarfs",
    Star,
    "M dwarfs ranked by coverage, isolation and brightness",
  ],
  deep: [
    "Deep Survey",
    ScanLine,
    "Broad periodic search across the Kepler field",
  ],
  long: ["Long Orbit", Clock3, "Include isolated, paired and irregular dips"],
  watch: [
    "Discovery Watch",
    Radio,
    "Check the TESS archive for new observations",
  ],
};
const groups = {
  board: "Signal leaderboard",
  outside: "Clean · Outside DR25",
  gap: "Clean · Short-duration gaps",
  outside2: "Tier 2 · Outside DR25",
  gap2: "Tier 2 · Short gaps",
  comparison: "Comparison sample",
  news: "Archive alerts",
  processed: "Recent profiles",
  multi: "Multi-planet hosts",
  rare: "Isolated events",
  ...Object.fromEntries(Object.entries(programs).map(([k, v]) => [k, v[0]])),
};
const num = (x, d = 2) =>
  x == null ? "—" : (Math.abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d);
const ppm = (x) => (x == null ? "—" : fmt(Math.round(x)) + " ppm");
const day = (x) => x?.slice(0, 10);
const date = (x) => new Date(x * 86400000 + Date.UTC(2009, 0, 1, 12));
const starId = () => location.hash.match(/^#stars\/(\d+)$/)?.[1] || "";
function useArchive(url, tick) {
  const [state, set] = useState({});
  useEffect(() => {
    if (!url) return;
    const ctrl = new AbortController();
    get(url, ctrl.signal)
      .then((value) => set({ url, value, error: false }))
      .catch(() => {
        if (!ctrl.signal.aborted)
          set((prev) => ({
            url,
            value: prev.url === url ? prev.value : undefined,
            error: true,
          }));
      });
    return () => ctrl.abort();
  }, [url, tick]);
  return state.url === url ? state : {};
}
function Guide({ text }) {
  return <p className="guidance">{text}</p>;
}
function Numbers({ items }) {
  return (
    <div className="readings">
      {items.map(([label, value]) => (
        <div key={label}>
          {label}
          <strong>{value}</strong>
        </div>
      ))}
    </div>
  );
}
function DownloadBuffer({ data }) {
  if (!data) return null;
  const gb = (n) => (n / 1e9).toFixed(2);
  const percent = (n) => Math.min(100, (n * 100) / data.capacity) + "%";
  return (
    <section className="downloadBuffer" aria-label="Kepler download buffer">
      <div>
        <h3>Kepler download buffer</h3>
        <strong>{data.state}</strong>
      </div>
      <div
        className="reserveTrack"
        role="meter"
        aria-label="Kepler data on disk"
        aria-valuemin={0}
        aria-valuemax={data.capacity}
        aria-valuenow={data.bytes}
        aria-valuetext={gb(data.bytes) + " GB of " + gb(data.capacity) + " GB"}
      >
        <span style={{ width: percent(data.bytes) }}></span>
        <i style={{ left: percent(data.target) }}></i>
      </div>
      <div>
        <span>
          {fmt(data.files)} stars ready · {fmt(data.active)} downloading
        </span>
        <span>
          {gb(data.bytes)} / {gb(data.capacity)} GB
        </span>
      </div>
      <p className="guidance">
        The marker shows the {gb(data.target)} GB reserve. If downloads stop for
        a minute, the search uses these verified files.
      </p>
    </section>
  );
}

function Table({ headers, rows }) {
  return (
    <div className="sTable">
      <table>
        <thead>
          <tr>
            {headers.map((x) => (
              <th key={x}>{x}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map((row, i) => (
            <tr key={i}>
              {row.map((cell, j) => (
                <td key={j}>{cell}</td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
function Overlay({ s, Plot }) {
  const p = s.profile,
    r = s.visit?.result,
    f = r?.fit,
    first = s.first;
  const [hover, setHover] = useState(null);
  const graphs = f
    ? [
        ["Kepler", r.kepler_fold],
        ["TESS · target fit", r.tess_fold],
      ]
    : [
        ["Kepler · early", first?.early_plot],
        ["Kepler · later", first?.late_plot],
      ];
  const hasData = graphs.some(([, points]) => points?.some((x) => x != null));
  const methods = {
    aperture: "Blended aperture",
    target: "Target fit",
    neighbor: "Bright neighbor",
  };
  const target = r?.tests.find((t) => t.method === "target"),
    sec = r?.sectors || [];
  const period = f?.period ?? first?.period ?? s.run?.period;
  return (
    <>
      <Numbers
        items={[
          [
            f?.fit ? "Refined period" : f ? "Reference period" : "Trial period",
            period ? num(period, 6) + " d" : "—",
          ],
          [
            "Kepler span",
            p.span ? fmt(Math.round(p.span)) + " d" : s.quarters + " quarters",
          ],
          ["3 h scatter", ppm(p.noise)],
          ["Nominal limit", ppm(p.limit)],
        ]}
      />
      {s.reference && <Reference doc={s.reference} />}
      {hasData && (
        <>
          <div className="sectionLine">
            <h3>{f ? "Telescope comparison" : "First-pass comparison"}</h3>
            <small>Flux change in ppm · independent scales</small>
          </div>
          <div className="sPlots">
            {graphs.map(([name, pts], i) => (
              <div
                key={name}
                className="sPlot"
                style={{ "--tone": i ? "var(--gold)" : "var(--a)" }}
                onPointerMove={(e) => {
                  const bounds = e.currentTarget
                    .querySelector("svg")
                    ?.getBoundingClientRect();
                  if (bounds)
                    setHover(
                      Math.min(
                        47,
                        Math.max(
                          0,
                          Math.round(
                            (47 * (e.clientX - bounds.left)) / bounds.width,
                          ),
                        ),
                      ),
                    );
                }}
                onPointerLeave={() => setHover(null)}
              >
                <div>
                  <b>{name}</b>
                  <span>{hover != null ? ppm(pts?.[hover]) : " "}</span>
                </div>
                {pts?.some((x) => x != null) ? (
                  <>
                    <Plot
                      points={pts}
                      color={i ? "#ffd18c" : "#64f5d3"}
                      label={name + " folded flux"}
                    />
                    <div className="sScale">
                      <span>−2</span>
                      <span>Transit center</span>
                      <span>+2</span>
                      {hover != null && (
                        <i style={{ left: (hover / 47) * 100 + "%" }} />
                      )}
                    </div>
                  </>
                ) : (
                  <Guide text="No usable fold." />
                )}
              </div>
            ))}
          </div>
          <Guide
            text={
              f
                ? "Each plot spans four transit durations. TESS uses the timing derived from Kepler alone."
                : "Both plots use the same trial period. A repeating pattern can come from a binary, a neighboring star or an instrument."
            }
          />
        </>
      )}
      {f && (
        <>
          <div className="sectionLine">
            <h3>Independent check</h3>
            <small>
              {f.name} · {f.fit ? "Kepler fit" : "Reference timing"}
            </small>
          </div>
          <div className="outcome">
            <Crosshair size={21} />
            <div>
              <b>
                {target?.snr == null
                  ? "Target unresolved"
                  : target.snr >= 5
                    ? "Repeat worth inspecting"
                    : "No convincing repeat at the predicted times"}
              </b>
              <div>
                {sec.filter((x) => x.used > 0).length} of {sec.length} sectors
                yielded data ·{" "}
                {sec.filter((x) => x.target_noise != null).length} yielded a
                target estimate
              </div>
            </div>
          </div>
          {r.tests.length > 0 && (
            <Table
              headers={["TESS extraction", "Windows", "Depth ± error", "S/N"]}
              rows={r.tests.map((t) => [
                methods[t.method],
                t.n,
                t.n && t.error != null
                  ? num(t.depth, 0) + " ± " + num(t.error, 0) + " ppm"
                  : "—",
                num(t.snr),
              ])}
            />
          )}
          <Guide
            text={
              "Kepler fitted depth " +
              ppm(f.depth_ppm) +
              ". Negative depth means brightening. Blending, measurement noise and timing drift can hide a transit."
            }
          />
        </>
      )}
      {r?.tess_dips && (
        <>
          <h3>TESS event search</h3>
          <p>
            {r.tess_dips.length} isolated dips with matching aperture direction
            across{" "}
            {r.sectors.filter((x) => x.target_noise && x.aperture_noise).length}{" "}
            usable sectors.
          </p>
          {r.tess_dips.length > 0 && (
            <Table
              headers={["Sector", "Center BKJD", "Depth", "S/N"]}
              rows={r.tess_dips.map((x) => [
                x.sector,
                num(x.day, 4),
                ppm(x.depth),
                num(x.snr),
              ])}
            />
          )}
          {r.pair_tests?.length > 0 && (
            <Table
              headers={["Epoch / period / method", "Windows", "Depth", "S/N"]}
              rows={r.pair_tests.map((x) => [
                x.signal,
                x.n,
                ppm(x.depth),
                num(x.snr),
              ])}
            />
          )}
        </>
      )}
      {first && (
        <>
          <h3>GPU screening</h3>
          <p>
            {fmt(first.trials)} trial periods · {fmt(first.points)} samples
          </p>
          {first.period ? (
            <Table
              headers={["Period range", "Best fit", "Later S/N", "First pass"]}
              rows={[
                [
                  "0.7–60 d",
                  num(first.period, 5) + " d",
                  num(first.holdout?.snr),
                  first.flags?.[0] || "Review",
                ],
                ...(first.extended
                  ? [
                      [
                        "60–300 d",
                        num(first.extended.period, 5) + " d",
                        num(first.extended.holdout.snr),
                        first.extended.flags[0] || "Review",
                      ],
                    ]
                  : []),
              ]}
            />
          ) : (
            <Guide text={first.status} />
          )}
          {s.run && s.run.status !== first.status && (
            <Guide text={"Original full-curve report · " + s.run.status} />
          )}
        </>
      )}
      {!hasData && !s.run && !p.span && (
        <div className="sWait">
          <Telescope size={26} />
          <div>
            <b>Awaiting first analysis</b>
            <p>
              {programs[s.program][2]}. Focus this star to prioritize its Kepler
              search and TESS check.
            </p>
          </div>
        </div>
      )}
      {p.long && <Events p={p} />}
      <Planets s={s} />
    </>
  );
}
function Planets({ s }) {
  const pl = s.planets;
  if (!pl.length) return null;
  return (
    <>
      <h3>Catalogued signals</h3>
      <Table
        headers={["Object", "Status", "Period", "First pass"]}
        rows={pl.map((v) => [
          v.name,
          v.status === "CONFIRMED" ? "Confirmed" : "Candidate",
          num(v.period, 5) + " d",
          s.first?.removed?.find((m) => m.name === v.name)?.model || "—",
        ])}
      />
      <Guide text="An excluded window has too few events to build a reliable template. Other models use the early quarters only." />
    </>
  );
}
function Reference({ doc }) {
  const r = doc.result,
    pl = doc.info.planet;
  return (
    <div className="sRef">
      <div className="sectionLine">
        <h3>{pl.name} · recovery test</h3>
        <small>Known planet</small>
      </div>
      {doc.info.search === "pair" ? (
        <>
          <p>
            The unmasked search found {r.pairs.length} possible pair. Compare
            the separation with the catalogue period of {num(pl.period, 4)}{" "}
            days.
          </p>
          <Table
            headers={["First BKJD", "Second BKJD", "Separation"]}
            rows={r.pairs.map((v) => [
              num(v.first, 4),
              num(v.second, 4),
              num(v.second - v.first, 4) + " d",
            ])}
          />
        </>
      ) : (
        <>
          <p>
            With {pl.name} withheld, the search found {num(r.period, 6)} d. The
            catalogue lists {num(pl.period, 6)} d.
          </p>
          <Table
            headers={["Early S/N", "Later S/N", "Decision"]}
            rows={[
              [num(r.training.snr), num(r.holdout.snr), r.flags[0] || "Passed"],
            ]}
          />
        </>
      )}
      <Guide
        text={
          "This separate control is excluded from the leaderboard. Replay on the station with ./verify " +
          doc.digest.slice(0, 12)
        }
      />
    </div>
  );
}
function Events({ p }) {
  const pairs = p.review_pairs ?? p.pairs ?? [],
    events = p.events || [];
  return (
    <>
      <div className="sectionLine">
        <h3>Isolated dips</h3>
        <small>{p.flag || "Exploratory search"}</small>
      </div>
      {p.caution && <Guide text={p.caution} />}
      {p.shared_epochs?.length > 0 && (
        <Guide
          text={
            p.shared_epochs.length +
            " dip times also occur in other stars. Shared events are omitted from ranking."
          }
        />
      )}
      {pairs.length > 0 && (
        <p className="accent">
          {pairs.length} possible {pairs.length === 1 ? "pair" : "pairs"} ·{" "}
          {pairs
            .slice(0, 3)
            .map((pair) =>
              pair.periods
                .slice(0, 3)
                .map((x) => num(x, 3))
                .join(" / "),
            )
            .join(", ")}{" "}
          d{pairs.length > 3 ? " …" : ""}
        </p>
      )}
      {events.length > 0 ? (
        <details className="sDetail" open={!!p.flag}>
          <summary>{events.length} events · Kepler time in BKJD</summary>
          <Table
            headers={["Center", "Duration", "Depth", "S/N", "Aperture dip"]}
            rows={events.map((e) => [
              num(e.day, 3),
              num(e.hours, 1) + " h",
              ppm(e.depth),
              num(e.snr, 1),
              p.shared_epochs?.includes(e.day)
                ? "Shared time"
                : e.aperture
                  ? "Yes"
                  : e.aperture == null
                    ? "—"
                    : "No",
            ])}
          />
        </details>
      ) : (
        <p>No isolated dips passed the search cuts.</p>
      )}
      {events.length > 0 && (
        <Guide text="Pair periods are possibilities compatible with gaps in the observations. Other stars and instrument artifacts can produce similar events." />
      )}
    </>
  );
}
function Track({ p, r }) {
  const segments = [
    ...(p.quarters || []).map(([q, a, b, n]) => ["Q" + q, a, b, n]),
    ...(r?.sectors || [])
      .filter((x) => x.start && x.used)
      .map((x) => ["S" + x.sector, x.start, x.end, x.used]),
  ];
  const [chosen, pick] = useState(null);
  if (!segments.length) return null;
  const start = Math.min(...segments.map((x) => x[1])),
    end = Math.max(...segments.map((x) => x[2])),
    span = end - start || 1;
  const focus = chosen || segments[0];
  return (
    <>
      <h3>Observation windows</h3>
      <div className="timeline">
        {["Q", "S"].map((k, i) => (
          <div key={k}>
            <label>{i ? "TESS" : "Kepler"}</label>
            <div>
              {segments
                .filter((x) => x[0][0] === k)
                .map((x) => (
                  <button
                    key={x[0]}
                    title={x[0] + " · " + fmt(x[3]) + " samples"}
                    aria-label={x[0]}
                    onPointerEnter={() => pick(x)}
                    onFocus={() => pick(x)}
                    onClick={() => pick(x)}
                    style={{
                      left: (100 * (x[1] - start)) / span + "%",
                      width: Math.max(0.4, (100 * (x[2] - x[1])) / span) + "%",
                      background: i ? "var(--gold)" : "var(--a)",
                    }}
                  />
                ))}
            </div>
          </div>
        ))}
        <div className="sDates">
          <span>{day(date(start).toISOString())}</span>
          <span>{day(date(end).toISOString())}</span>
        </div>
      </div>
      <p>
        {focus[0]} · {day(date(focus[1]).toISOString())} –{" "}
        {day(date(focus[2]).toISOString())} · {fmt(focus[3])} samples
      </p>
    </>
  );
}
function Timeline({ s }) {
  const p = s.profile,
    r = s.visit?.result;
  const fits = [
    r?.fit || p.timing,
    ...(p.known_timings || r?.controls || []),
  ].filter((x, i, arr) => x && arr.findIndex((y) => y?.name === x.name) === i);
  return (
    <>
      <Track p={p} r={r} />
      <h3>Kepler coverage</h3>
      <p>
        {p.quarters?.length ?? s.quarters} quarters ·{" "}
        {p.quarters
          ? fmt(p.quarters.reduce((n, v) => n + v[3], 0)) + " samples"
          : "catalogue coverage"}
      </p>
      {p.quarters?.length > 0 && (
        <details className="sDetail">
          <summary>Quarter details</summary>
          <Table
            headers={["Quarter", "Start BKJD", "End BKJD", "Samples"]}
            rows={p.quarters.map(([q, a, b, n]) => [
              "Q" + q,
              num(a),
              num(b),
              fmt(n),
            ])}
          />
        </details>
      )}
      <h3>TESS sectors</h3>
      {r?.sectors.length ? (
        <Table
          headers={[
            "Sector",
            "Samples",
            "Aperture noise",
            "Target noise",
            "Target S/N",
          ]}
          rows={r.sectors.map((x) => [
            x.sector,
            fmt(x.used),
            ppm(x.aperture_noise),
            ppm(x.target_noise),
            num(x.target?.snr),
          ])}
        />
      ) : (
        <p>
          {s.visit
            ? s.visit.sectors.length +
              " listed · " +
              (s.visit.sectors.join(", ") || "no coverage")
            : "No archive check yet."}
        </p>
      )}
      {fits.length > 0 && <h3>Transit timing residuals</h3>}
      {fits.map((f) => (
        <Timing key={f.name} f={f} />
      ))}
    </>
  );
}
function Timing({ f }) {
  const pts = f.timings;
  const max = Math.max(1, ...pts.map((x) => Math.abs(x[1]))),
    start = pts[0]?.[0],
    span = pts.at(-1)?.[0] - start || 1;
  return (
    <details className="sDetail" open={pts.length > 1}>
      <summary>
        {f.name} · {pts.length} measured events
        {f.scatter_min != null
          ? " · " + num(f.scatter_min, 1) + " min scatter"
          : ""}
      </summary>
      {pts.length > 1 && (
        <svg
          className="timing"
          viewBox="0 0 640 95"
          role="img"
          aria-label="Timing residuals in minutes versus Kepler time"
        >
          <path d="M12 47H628" stroke="#577184" strokeDasharray="4 4" />
          {pts.map(([t, y, z]) => (
            <circle
              key={t}
              cx={12 + (616 * (t - start)) / span}
              cy={47 - (40 * y) / max}
              r="2.7"
              fill="#64f5d3"
            >
              <title>{t + " BKJD · " + y + " min · S/N " + z}</title>
            </circle>
          ))}
        </svg>
      )}
      <Guide
        text={
          pts.length > 1
            ? "Observed minus calculated time, ±" +
              num(max, 1) +
              " minutes. Individual timing offsets are exploratory."
            : "Too few individually timed events to measure variations."
        }
      />
    </details>
  );
}
function Calendar({ s }) {
  const [filter, choose] = useState("");
  const windows = s.calendar.filter(
    (x) => Date.parse(x.time) > Date.now() && (!filter || x.name === filter),
  );
  const fit = s.visit?.result.fit;
  return (
    <>
      <div className="sectionLine">
        <h3>Next 60 days</h3>
        <select
          aria-label="Planet filter"
          value={filter}
          onChange={(e) => choose(e.target.value)}
        >
          <option value="">All signals</option>
          {[...new Set(s.calendar.map((x) => x.name))].map((name) => (
            <option key={name}>{name}</option>
          ))}
        </select>
      </div>
      <Guide text="Approximate centers at Earth in UTC, up to 50 per signal. Timing errors accumulate over years. Check the latest observations before planning a telescope visit." />
      {fit && (
        <p>
          {fit.fit ? "Kepler fit" : "Input period"} · {num(fit.period, 8)} d
          {fit.period_error_s != null
            ? " · formal period error " + num(fit.period_error_s, 2) + " s"
            : ""}
        </p>
      )}
      {windows.length ? (
        <Table
          headers={["Date · UTC", "Center", "Signal", "Duration", "Source"]}
          rows={windows.map((x) => [
            day(x.time),
            x.time.slice(11, 16),
            x.name,
            num(x.hours, 1) + " h",
            x.source.toLowerCase(),
          ])}
        />
      ) : (
        <p>No predicted transits for this selection.</p>
      )}
    </>
  );
}
function Evidence({ s, onRun }) {
  const p = s.profile,
    w = s.watch,
    host = s.planets[0],
    near = s.nearby || [];
  return (
    <>
      <Numbers
        items={[
          ["Gaia G", num(s.mag)],
          ["Crowding", num(s.crowd, 3)],
          ["PSF fraction", num(s.psf, 3)],
          [
            "Type",
            s.red
              ? "M dwarf"
              : host?.temperature
                ? host.temperature + " K"
                : "Unknown",
          ],
        ]}
      />
      <h3>Detectability</h3>
      <p>
        {p.limit
          ? "About " + ppm(p.limit) + " for five 3-hour dips at 7σ."
          : "Awaiting enough Kepler samples."}{" "}
        This estimate assumes independent noise. It does not measure
        completeness.
      </p>
      {s.calibration.length > 0 && (
        <p>
          {s.calibration.filter((x) => x.recovered).length} /{" "}
          {s.calibration.filter((x) => x.ppm).length} injected periods found
          among the six strongest early peaks.
        </p>
      )}
      <h3>Neighboring stars</h3>
      {near.length ? (
        <Table
          headers={["KIC", "Separation", "Gaia G", "Relative brightness"]}
          rows={near.map((n) => [
            n.kic || "—",
            num(n.distance) + "″",
            num(n.mag),
            s.mag == null ? "—" : num(10 ** (0.4 * (s.mag - n.mag))) + "×",
          ])}
        />
      ) : (
        <p>No catalogued neighbors in this view.</p>
      )}
      <Guide text="Nearest KBONUS sources. The TESS target estimate fits approximate star profiles simultaneously. Crowded fields can remain unresolved." />
      <h3>Observation record</h3>
      <p>
        {w
          ? w.reason +
            " · " +
            (w.last
              ? "last checked " + day(w.last)
              : "awaiting archive check") +
            (w.next
              ? " · next due " + day(new Date(w.next * 1000).toISOString())
              : "")
          : "Outside the watchlist"}
      </p>
      {w?.error && <p className="gold">{w.error}</p>}
      <div className="actions">
        {s.run && (
          <button onClick={() => onRun(s.run.id)}>
            Kepler report <ArrowUpRight size={16} />
          </button>
        )}
        {s.visit && (
          <a
            download={"KIC-" + s.kic + "-watch.json"}
            href={"/api/watch?kic=" + s.kic}
          >
            <Download size={15} />
            Archive report
          </a>
        )}
        <a download={"KIC-" + s.kic + ".json"} href={"/api/star?kic=" + s.kic}>
          <Download size={15} />
          Star data
        </a>
      </div>
      {s.visit && <code className="sDigest">SHA-256 · {s.visit.digest}</code>}
    </>
  );
}
function Profile({ s, onMap, onRun, Plot, refresh }) {
  const [tab, setTab] = useState("Overview"),
    [posting, post] = useState("");
  async function focus() {
    post("Adding…");
    try {
      const res = await fetch("/api/focus", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ kic: s.kic }),
      });
      if (!res.ok) throw Error();
      post("");
      refresh();
    } catch {
      post("Retry focus");
    }
  }
  const active = s.watch?.urgent >= 90;
  return (
    <>
      <div className="starHead">
        <div>
          <div className="eyebrow">
            {programs[s.program][0]} ·{" "}
            {s.profile.extended
              ? "Extended period"
              : s.profile.flag ||
                (s.watch?.urgent === 100 ? s.watch.reason : s.run?.status) ||
                s.watch?.reason ||
                "Catalogue"}
          </div>
          <h2>KIC {s.kic}</h2>
          <div className="sCoords">
            RA {num(s.ra, 5)}° &nbsp; Dec {num(s.dec, 5)}° &nbsp; G {num(s.mag)}
          </div>
        </div>
        <div className="actions">
          <button
            onClick={() =>
              onMap({
                id: s.run?.id || "kic-" + s.kic,
                ra: s.ra,
                dec: s.dec,
                source: "kepler",
                name: "KIC " + s.kic,
                status: s.run?.status || "Catalogue",
                pending: !s.run,
              })
            }
          >
            <MapPin size={15} />
            Sky map
          </button>
          <button
            className="primary"
            title="Prioritize in this program and request full archive checks"
            onClick={focus}
            disabled={active || posting === "Adding…"}
          >
            {active ? <Check size={15} /> : <Telescope size={15} />}
            {active ? "Priority watch" : posting || "Focus star"}
          </button>
        </div>
      </div>
      <div className="sTabs">
        {["Overview", "Coverage", "Timeline", "Transits", "Evidence"].map(
          (x) => (
            <button aria-pressed={x === tab} key={x} onClick={() => setTab(x)}>
              {x}
            </button>
          ),
        )}
      </div>
      {tab === "Overview" ? (
        <Overlay s={s} Plot={Plot} />
      ) : tab === "Coverage" ? (
        <Coverage s={s} Table={Table} />
      ) : tab === "Timeline" ? (
        <Timeline s={s} />
      ) : tab === "Transits" ? (
        <>
          <Forecast s={s} Table={Table} />
          <Calendar s={s} />
        </>
      ) : (
        <Evidence s={s} onRun={onRun} />
      )}
    </>
  );
}
export default function Stars({ tick, onRun, onMap, Plot, seen, markRead }) {
  const [group, choose] = useState("board"),
    [q, search] = useState(""),
    [term, setTerm] = useState(""),
    [offset, page] = useState(0),
    [id, select] = useState(starId),
    [revision, bump] = useState(0);
  const current = tick + "-" + revision;
  const { value: o, error } = useArchive("/api/observatory", current);
  const survey = useArchive("/api/survey", current);
  const list = ["news", "board"].includes(group) && !term ? group : null;
  const { value: matches, error: failed } = useArchive(
    !list
      ? "/api/stars?" + new URLSearchParams({ group, q: term, offset })
      : null,
    current,
  );
  const rows = list ? o?.[list] : matches?.rows;
  const k = id || o?.board?.[0]?.kic || "3239945";
  const { value: s, error: missing } = useArchive(
    "/api/star?kic=" + k,
    current,
  );
  const panel = useRef(null),
    library = useRef(null);
  useEffect(() => {
    const onHash = () => select(starId());
    window.addEventListener("hashchange", onHash);
    window.scrollTo(0, 0);
    return () => window.removeEventListener("hashchange", onHash);
  }, []);
  useEffect(() => {
    const timer = setTimeout(() => {
      setTerm(q.trim());
      page(0);
    }, 250);
    return () => clearTimeout(timer);
  }, [q]);
  useEffect(() => {
    if (library.current) library.current.scrollTop = 0;
  }, [term, offset, group]);
  const updates = o?.news.filter((x) => x.stamp > seen).length;
  function change(g) {
    choose(g);
    search("");
    setTerm("");
    page(0);
    if (g === "news" && o.news.length) markRead(o.news[0].stamp);
  }
  function go() {
    requestAnimationFrame(() => {
      if (matchMedia("(max-width:820px)").matches)
        panel.current?.scrollIntoView({ block: "start" });
    });
  }
  if (!o)
    return (
      <main className="empty">
        {error
          ? "Star archive unavailable. Retrying…"
          : "Opening star archive…"}
      </main>
    );
  return (
    <main className="stars">
      <div className="sBanner">
        <div>
          <h1>Star observatory</h1>
          <p>
            {fmt(o.programs.watch.size)} watched · {fmt(o.multi)} multi-planet
            hosts · {fmt(o.launches)} scans
          </p>
        </div>
        <div className="actions">
          <button
            onClick={() => change("board")}
            className={group === "board" ? "primary" : ""}
          >
            <ChartNoAxesCombined size={16} />
            Leaderboard
          </button>
          <button
            onClick={() => change("news")}
            className={group === "news" ? "primary" : ""}
          >
            <Bell size={16} />
            Alerts {updates > 0 && <b>{updates}</b>}
          </button>
        </div>
      </div>
      <div className="sLayout">
        <div className="programs">
          {Object.entries(programs).map(([g, [name, Icon, desc]]) => {
            let p = o.programs[g];
            return (
              <button
                key={g}
                title={desc}
                aria-pressed={group === g && !term}
                onClick={() => change(g)}
              >
                <div>
                  <Icon size={19} />
                  <b>{name}</b>
                  <span>
                    {Math.round((100 * p.done) / Math.max(1, p.size))}%
                  </span>
                </div>
                <small>
                  <strong>{fmt(p.done)}</strong> / {fmt(p.size)}{" "}
                  {g === "watch" ? "checked" : "scanned"}
                </small>
              </button>
            );
          })}
        </div>
        {survey.error ? (
          <p role="alert">Coverage service unavailable. Retrying…</p>
        ) : (
          <Survey data={survey.value} Table={Table} change={change} />
        )}
        <div className="starGrid">
          <section className="library panel">
            <label className="search">
              <Search size={17} />
              <input
                type="search"
                placeholder="KIC or planet"
                aria-label="KIC or planet name"
                value={q}
                onChange={(e) => search(e.target.value)}
              />
            </label>
            <select
              aria-label="Star list"
              value={group}
              onChange={(e) => change(e.target.value)}
            >
              {Object.entries(groups).map(([v, n]) => (
                <option value={v} key={v}>
                  {n}
                </option>
              ))}
            </select>
            <div className="sHint">
              {term
                ? "Searching all programs"
                : list === "board"
                  ? "Periodic checks first, then rare dips. Every signal here needs review."
                  : list === "news"
                    ? "Latest updates · UTC"
                    : programs[group]?.[2] || groups[group]}
            </div>
            <div className="sList" ref={library}>
              {!rows ? (
                <p>{failed ? "Search unavailable. Retrying…" : "Searching…"}</p>
              ) : !rows.length ? (
                <p>No matches found.</p>
              ) : (
                rows.map((row, i) => (
                  <a
                    key={row.kic + "-" + i}
                    aria-current={row.kic === k ? "true" : undefined}
                    href={"#stars/" + row.kic}
                    onClick={go}
                  >
                    {list === "board" && (
                      <em>{(i + 1).toString().padStart(2, "0")}</em>
                    )}
                    <div>
                      <strong>KIC {row.kic}</strong>
                      <small>
                        {list === "board"
                          ? row.category +
                            (row.period
                              ? " · " + num(row.period, 4) + " d"
                              : "")
                          : list === "news"
                            ? row.message
                            : row.confirmed
                              ? row.confirmed +
                                " confirmed · " +
                                row.quarters +
                                " quarters"
                              : row.reason || programs[row.program]?.[0]}
                      </small>
                      {list === "news" && (
                        <small>{stamp(row.stamp).slice(0, 16)}</small>
                      )}
                    </div>
                    {list === "board" ? (
                      <span>
                        {row.snr != null ? "TESS" : "S/N"}
                        <b>{num(row.snr ?? row.score, 1)}</b>
                      </span>
                    ) : (
                      <ChevronRight size={16} />
                    )}
                  </a>
                ))
              )}
            </div>
            {!list && (
              <div className="pagination">
                <button
                  aria-label="Previous stars"
                  disabled={!offset}
                  onClick={() => page(offset - 20)}
                >
                  <ChevronLeft size={15} />
                </button>
                {1 + offset / 20}
                <button
                  aria-label="Next stars"
                  disabled={!matches?.more}
                  onClick={() => page(offset + 20)}
                >
                  <ChevronRight size={15} />
                </button>
              </div>
            )}
          </section>
          <section className="profile panel" ref={panel}>
            {s ? (
              <Profile
                key={s.kic}
                s={s}
                onMap={onMap}
                onRun={onRun}
                Plot={Plot}
                refresh={() => bump((x) => x + 1)}
              />
            ) : (
              <p>
                {missing
                  ? "Couldn’t find this star. Choose another target."
                  : "Loading observations…"}
              </p>
            )}
          </section>
        </div>
        {o.performance?.since && (
          <div className="sActivity panel">
            <h2>Search performance</h2>
            <Numbers
              items={[
                ["Stars scanned · past hour", fmt(o.performance.completed)],
                ["Periods tested · past hour", fmt(o.performance.periods)],
                ["Mean download · past hour", o.performance.fetch + " s"],
                ["Quick control share", o.performance.calibration + "%"],
              ]}
            />
            <Guide
              text={
                "Quick control share covers the lightweight first-pass checks only, measured since " +
                stamp(o.performance.since) +
                " UTC. Downloads overlap."
              }
            />
            <DownloadBuffer data={o.buffer} />
          </div>
        )}
        <div className="sBottom">
          Program cards show completion. The discovery queue shows target
          shares.{" "}
          <a href="#stars/3239945" onClick={go}>
            Kepler-167 e reference ↗
          </a>
          <a href="#stars/6541920" onClick={go}>
            Kepler-11 g reference ↗
          </a>
        </div>
      </div>
    </main>
  );
}
