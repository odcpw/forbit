import React, { useState, useRef, useEffect, useMemo } from "react";
import {
  Plus,
  Minus,
  Scan,
  Grid3x3,
  Tags,
  Maximize,
  Minimize,
  Navigation,
  ChevronRight,
  ArrowUpRight,
  Search,
  Info,
  X,
  Radio,
  Orbit,
  Activity,
  Crosshair,
} from "lucide-react";
import { startSky, colors } from "./FlightSky";
import { get, fmt, stamp } from "./shared";
import "./flight.css";
import Ledger from "./Ledger";
import Secondary from "./Secondary";
import Exploration from "./Exploration";
import Wavelengths from "./Wavelengths";
const published = import.meta.env.MODE === "showcase";

const missions = Object.keys(colors);
function mixed(points) {
  const groups = missions.map((source) =>
    points.filter((p) => p.source === source),
  );
  return Array.from(
    { length: Math.max(...groups.map((g) => g.length)) },
    (_, i) => groups.map((g) => g[i]).filter(Boolean),
  ).flat();
}
function age(t, now) {
  const n = Math.max(0, (Date.parse(now) - Date.parse(t)) / 1000);
  return n < 60
    ? Math.floor(n) + "s"
    : n < 3600
      ? Math.floor(n / 60) + "m"
      : n < 86400
        ? Math.floor(n / 3600) + "h"
        : Math.floor(n / 86400) + "d";
}
const tick = (a, r) => [
  85 + Math.sin((a * Math.PI) / 180) * r,
  77 - Math.cos((a * Math.PI) / 180) * r,
];
function Gauge({ title, value, unit, max, color, note }) {
  const pct = Number.isFinite(value)
    ? Math.min(1, Math.max(0, value / max))
    : 0;
  const angle = -120 + 240 * pct;
  const arc =
    "M " +
    tick(-120, 64).join(" ") +
    " A64 64 0 1 1 " +
    tick(120, 64).join(" ");
  return (
    <div
      className="instrument"
      style={{ "--ink": color }}
      title={title + " · scale 0–" + fmt(max) + " " + unit}
    >
      <svg
        viewBox="0 0 170 120"
        role="img"
        aria-label={title + " " + (value ?? "unavailable") + " " + unit}
      >
        <path
          d={arc}
          fill="none"
          stroke="#293847"
          strokeWidth="6"
          strokeLinecap="round"
        />
        {pct > 0 && (
          <path
            d={arc}
            pathLength="1"
            fill="none"
            stroke={color}
            strokeWidth="6"
            strokeLinecap="round"
            strokeDasharray={pct + " 1"}
          />
        )}
        {Array.from({ length: 49 }, (_, i) => {
          const a = i * 5 - 120,
            [x1, y1] = tick(a, 55),
            [x2, y2] = tick(a, i % 6 === 0 ? 47 : 51);
          return (
            <line
              key={i}
              x1={x1}
              y1={y1}
              x2={x2}
              y2={y2}
              strokeWidth={i % 6 === 0 ? 1.65 : 1}
              stroke={i / 48 <= pct ? color : "#536676"}
            />
          );
        })}
        {value != null && (
          <g transform={"rotate(" + angle + " 85 77)"}>
            <path d="M85 2l-4 12h8z" fill="white" />
            <circle cx="85" cy="13" r="3.5" fill="white" />
          </g>
        )}
        <text
          x="85"
          y="78"
          textAnchor="middle"
          fill="white"
          fontSize={value >= 10000 ? 25 : 30}
          fontWeight="620"
          letterSpacing="-1"
        >
          {value == null ? "—" : fmt(value)}
        </text>
        <text
          x="85"
          y="98"
          textAnchor="middle"
          fill={color}
          fontSize="12"
          fontWeight="620"
        >
          {unit}
        </text>
      </svg>
      <b>{title}</b>
      <small>{note}</small>
    </div>
  );
}
function Instruments({ data, flight, show }) {
  const s = data.stats,
    z = flight?.streams.ztf?.hour,
    r = flight?.streams.rubin?.hour;
  const count = z != null && r != null ? z + r : null;
  return (
    <section className="instruments" aria-label="Live instruments">
      <Gauge
        title="Kepler screens"
        value={s.first?.last_hour}
        unit="targets / h"
        max={2000}
        color="#6bdcff"
        note={fmt(s.first?.last_minute) + " in the last minute"}
      />
      <Gauge
        title="Alert intake"
        value={count}
        unit="packets / h"
        max={8000}
        color="#bba1ff"
        note={
          count == null
            ? "Waiting for feeds"
            : flight.streams.ztf?.prompt == null ||
                flight.streams.rubin?.prompt == null
              ? "Timing unavailable"
              : fmt(flight.streams.ztf.prompt + flight.streams.rubin.prompt) +
                " within 60 s"
        }
      />
      <Gauge
        title="Whole GPU load"
        value={s.load}
        unit="%"
        max={100}
        color="#62eac0"
        note={
          s.watts == null ? "Power unavailable" : "RTX 3090 · " + s.watts + " W"
        }
      />
      <Gauge
        title="GPU temperature"
        value={s.temperature}
        unit="°C"
        max={100}
        color="#ffba6a"
        note="Thermal guard at 80 °C"
      />
      <Gauge
        title="Replay cache"
        value={flight ? Math.round(flight.storage / 1e8) / 10 : null}
        unit="GB"
        max={(flight?.capacity || 45e9) / 1e9}
        color="#88acff"
        note={
          flight
            ? fmt(
                (flight.capacity - flight.storage) / 1e9 < 0
                  ? 0
                  : Math.round((flight.capacity - flight.storage) / 1e8) / 10,
              ) +
              " GB left of " +
              flight.capacity / 1e9
            : "Waiting for storage"
        }
      />
      <button
        className="meterMore"
        onClick={show}
        title="Instrument details"
        aria-label="Instrument details"
      >
        <Activity size={16} />
      </button>
    </section>
  );
}
function Tool({ label, children, ...props }) {
  return (
    <button type="button" title={label} aria-label={label} {...props}>
      {children}
    </button>
  );
}
function Source({ row }) {
  return (
    <span className="sourcePin" style={{ "--pin": colors[row.source] }}>
      <i />
      {row.source}
    </span>
  );
}
function Description({ row, now }) {
  return (
    <>
      {row.status === "Rubin alert" ? "Alert" : row.status}
      {row.received && row.stamp
        ? " · observed " + age(row.stamp, now) + " ago"
        : ""}
    </>
  );
}
function More({ dialog, data, flight, children }) {
  const a = flight?.analysis;
  return (
    <dialog
      ref={dialog}
      className="flightInfo"
      aria-labelledby="flightInfoTitle"
    >
      <div className="infoTop">
        <h2 id="flightInfoTitle">Inside the observatory</h2>
        <Tool label="Close details" onClick={() => dialog.current.close()}>
          <X size={18} />
        </Tool>
      </div>
      <p>
        Drag the sky or use the arrow keys. Scroll, pinch or press + and − to
        zoom. Home returns to the Kepler field. The map shows directions on the
        sky. The flight changes your viewing angle, not the distance to a star.
      </p>
      <p>
        Targets are a sample of current and reference observations. A period is
        a search peak. Alerts, including replays, can repeat for one object.
        TESS markers locate image strips.
      </p>
      <div className="flightLinks">
        <a href="#log">{fmt(data.stats.stars)} stars screened</a>
        <a href="#follow">
          {fmt(data.stats.pending + data.stats.leads)} awaiting review
        </a>
        <a href="#map">{fmt(data.stats.tracks)} linked tracks</a>
      </div>
      <h3>Background research</h3>
      <p>
        {fmt(flight?.kepler?.items)} cached Kepler curves and{" "}
        {fmt(flight?.k2?.items)} K2 products. The cache has a 45 GB ceiling
        including headroom for database writes. Rate gauges use rolling counts
        over the past hour.
      </p>
      {a && (
        <p>
          {fmt(a.processed?.kepler)} Kepler replays and {fmt(a.processed?.k2)}{" "}
          K2 runs. Blind period comparison • {a.completed} stars tested in
          batches of {a.batch}. Research only. All promotions and outreach
          require manual review. <a href="#lab">View lab ↗</a>
        </p>
      )}
      <Ledger flight={flight} />
      <Secondary />
      <Wavelengths />
      <Exploration />
      {!flight?.research && a?.latest && (
        <div className="batchResult">
          <b>Closed batch {a.latest.number} · injected signals</b>
          <p>
            {a.latest.baseline} recovered with the original search and{" "}
            {a.latest.candidate} with competing periods. {a.latest.skipped}{" "}
            skipped. {a.latest.extra} hosts with new control triggers.
          </p>
          <a href={"/api/closed-batch?number=" + a.latest.number} download>
            Download offline statistical replay ↓
          </a>
          <small>Measurement SHA-256</small>
          <code>{a.latest.digest}</code>
        </div>
      )}
      <h3>Public alert streams</h3>
      {Object.entries(flight?.streams || {}).map(([name, s]) => (
        <p key={name}>
          {name === "ztf" ? "ZTF" : "Rubin"} · {s.state} · {fmt(s.topics)}{" "}
          filters · {fmt(s.skipped)} skipped · {fmt(s.gaps)} gaps this session
          <br />
          {s.lastPacket && (
            <>Last packet {age(s.lastPacket, flight.stamp)} ago · </>
          )}
          {s.recentObservation && (
            <>
              Newest observation in the past hour’s intake{" "}
              {age(s.recentObservation, flight.stamp)} ago
              <br />
            </>
          )}
          Last check {stamp(s.stamp)} UTC
          {s.notices?.map((n) => (
            <span key={n.topic}>
              <br />
              {n.topic} · {n.message} · {stamp(n.produced)} UTC
            </span>
          ))}
        </p>
      ))}
      <p>
        Intake includes archive catch-up. Observation times and packet receipt
        times are shown separately. <a href="#fresh">View fresh sky ↗</a>
      </p>
      <div
        onClick={(e) => {
          if (e.target.closest("button.caption")) dialog.current.close();
        }}
      >
        {children}
      </div>
      <p>
        Data from MAST and{" "}
        <a href="https://lasair-lsst.readthedocs.io/en/develop/core_functions/alert-streams.html">
          Lasair
        </a>
        . Sky textures by Ernie Wright, NASA Scientific Visualization Studio ·{" "}
        <a href="https://svs.gsfc.nasa.gov/3895/">Deep Star Maps</a> and{" "}
        <a href="https://svs.gsfc.nasa.gov/4851/">Milky Way</a>. Background
        colors enhanced for orientation.{" "}
        <a href="/stars-license.txt">Star catalogue credit</a>.
      </p>
    </dialog>
  );
}
export default function Flight({ data, onRun, children, onInfo }) {
  const [local, setFlight] = useState(null),
    [error, setError] = useState(false),
    [pinned, pin] = useState(null);
  const [filter, setFilter] = useState("All"),
    [query, search] = useState(""),
    [wide, expand] = useState(false);
  const [grid, gridOn] = useState(true),
    [labels, labelsOn] = useState(true);
  const host = useRef(),
    sky = useRef(),
    center = useRef(),
    fov = useRef(),
    dialog = useRef(),
    scroll = useRef();
  const flight = published ? data.flight : local;
  const points = useMemo(() => mixed(flight?.points || []), [flight]);
  const chosen =
    points.find((row) => row.uid === pinned?.uid) || pinned || points[0];
  const scene = useRef();
  scene.current = {
    points: chosen && !points.includes(chosen) ? [chosen, ...points] : points,
    chosen,
    grid,
    labels,
  };
  function select(row) {
    pin(row);
    sky.current?.fly(row);
    if (host.current.getBoundingClientRect().top < -45)
      host.current.scrollIntoView({ block: "start" });
  }
  function reset() {
    pin(null);
    sky.current?.reset();
  }
  useEffect(() => {
    if (published) return;
    const ctrl = new AbortController();
    get(
      "/api/flight",
      AbortSignal.any([ctrl.signal, AbortSignal.timeout(10000)]),
    )
      .then((d) => {
        if (!ctrl.signal.aborted) {
          setFlight(d);
          pin((p) => (p ? d.points.find((r) => r.uid === p.uid) || p : null));
          setError(false);
        }
      })
      .catch(() => {
        if (!ctrl.signal.aborted) setError(true);
      });
    return () => ctrl.abort();
  }, [data.utc]);
  useEffect(() => {
    const key = (e) => {
      if (e.key === "Escape" && !document.querySelector("dialog[open]"))
        expand(false);
    };
    window.addEventListener("keydown", key);
    sky.current = startSky(host.current, scene, select, (v, gl) => {
      center.current.textContent =
        "RA " +
        v.ra.toFixed(2) +
        "°   DEC " +
        (v.dec >= 0 ? "+" : "") +
        v.dec.toFixed(2) +
        "°";
      fov.current.textContent =
        (gl ? "" : "2D  ") + "FOV " + v.fov.toFixed(2) + "°";
    });
    return () => {
      window.removeEventListener("keydown", key);
      sky.current.close();
    };
  }, []);
  useEffect(() => {
    sky.current?.request();
  }, [flight, pinned, grid, labels]);
  useEffect(() => {
    scroll.current.scrollTop = 0;
  }, [query, filter]);
  const show = published ? onInfo : () => dialog.current.showModal();
  const list = points.filter(
    (row) =>
      (filter === "All" || row.source === filter) &&
      [row.name, row.source, row.status]
        .join(" ")
        .toLowerCase()
        .includes(query.trim().toLowerCase()),
  );
  return (
    <main className={"flight" + (wide ? " wide" : "")}>
      <section className="chartSky" aria-label="Interactive sky" ref={host}>
        <canvas aria-hidden="true" />
        <canvas
          aria-label="Sky map. Drag or use arrow keys to pan, plus or minus to zoom, Home to reset."
          tabIndex="0"
        />
        <div className="skyTitle">
          <div>
            <Crosshair size={19} />
            Sky explorer
            <Tool label="About this observatory" onClick={show}>
              <Info size={16} />
            </Tool>
          </div>
          <span ref={center} />
        </div>
        <div className="skyTools">
          <Tool
            label="Coordinate grid"
            aria-pressed={grid}
            onClick={() => gridOn(!grid)}
          >
            <Grid3x3 size={17} />
          </Tool>
          <Tool
            label="Object names"
            aria-pressed={labels}
            onClick={() => labelsOn(!labels)}
          >
            <Tags size={17} />
          </Tool>
          <Tool
            label={wide ? "Exit expanded view" : "Expand sky"}
            onClick={() => expand(!wide)}
          >
            {wide ? <Minimize size={18} /> : <Maximize size={18} />}
          </Tool>
        </div>
        <div className="skyZoom">
          <Tool label="Zoom in" onClick={() => sky.current.zoom(0.56)}>
            <Plus size={19} />
          </Tool>
          <Tool label="Zoom out" onClick={() => sky.current.zoom(1.8)}>
            <Minus size={19} />
          </Tool>
          <Tool label="Reset to Kepler field" onClick={reset}>
            <Scan size={18} />
          </Tool>
        </div>
        <span className="fieldAngle" ref={fov} />
        <button
          className="targetJump"
          onClick={() =>
            scroll.current.parentElement.scrollIntoView({ block: "start" })
          }
        >
          Targets ↓
        </button>
        {chosen && (
          <div className="targetCard" aria-live="polite">
            <div className="flightMeta">
              <Source row={chosen} />
              <span>
                <Description row={chosen} now={flight.stamp} />
              </span>
            </div>
            <h1>{chosen.name}</h1>
            <div className="skyCoords">
              RA {chosen.ra.toFixed(4)}° &nbsp; DEC {chosen.dec >= 0 ? "+" : ""}
              {chosen.dec.toFixed(4)}°
            </div>
            {chosen.period > 0 && (
              <p>
                Period peak <b>{chosen.period.toFixed(4)} d</b>
              </p>
            )}
            {chosen.received && (
              <p>
                Observed {stamp(chosen.stamp) || "unknown"} UTC
                <br />
                Received {stamp(chosen.received)} UTC
              </p>
            )}
            <div className="flightActions">
              <button onClick={() => select(chosen)}>
                <Navigation size={15} />
                Fly to target
              </button>
              {published ? (
                <button
                  onClick={() => {
                    expand(false);
                    onRun(chosen);
                  }}
                >
                  {chosen.report ? "Observation" : "Details"}{" "}
                  <ArrowUpRight size={16} />
                </button>
              ) : chosen.report ? (
                <button
                  onClick={() => {
                    expand(false);
                    onRun(chosen.report);
                  }}
                >
                  Report <ArrowUpRight size={16} />
                </button>
              ) : (
                <a
                  href={
                    chosen.source === "Kepler"
                      ? "#stars/" + chosen.name.slice(4)
                      : chosen.source === "K2"
                        ? "#lab"
                        : "#fresh"
                  }
                >
                  {chosen.source === "Kepler"
                    ? "Star file"
                    : chosen.source === "K2"
                      ? "Lab"
                      : "Fresh sky"}{" "}
                  <ArrowUpRight size={16} />
                </a>
              )}
            </div>
          </div>
        )}
      </section>
      <aside className="targetRail">
        <div className="railHead">
          <h2>
            Targets <span>{list.length}</span>
          </h2>
          <button className="sample" onClick={show}>
            <Radio size={15} />
            {error || data.stale
              ? "Stale"
              : flight?.errors?.length
                ? "Partial"
                : "Sky sample"}
          </button>
        </div>
        <label className="targetSearch">
          <Search size={17} />
          <input
            value={query}
            onChange={(e) => search(e.target.value)}
            type="search"
            aria-label="Find targets"
            placeholder="Search targets…"
          />
        </label>
        <div className="missionFilters">
          {["All", ...missions].map((m) => (
            <button
              key={m}
              aria-pressed={filter === m}
              onClick={() => setFilter(m)}
            >
              {m}
            </button>
          ))}
        </div>
        <div className="targetScroll" ref={scroll}>
          {!list.length && (
            <p>
              {error
                ? "Cannot load sky sample. Retrying…"
                : flight
                  ? "No matching targets in this sample."
                  : "Loading coordinates…"}
            </p>
          )}
          {list.map((row) => (
            <button
              className="flightRow"
              aria-pressed={row.uid === chosen?.uid}
              key={row.uid}
              onClick={() => select(row)}
            >
              <span
                className="rowSymbol"
                style={{ "--pin": colors[row.source] }}
              >
                {row.source === "Kepler" || row.source === "K2" ? (
                  <Orbit size={19} />
                ) : row.source === "TESS" ? (
                  <Scan size={18} />
                ) : (
                  <Radio size={18} />
                )}
              </span>
              <span>
                <b>{row.name}</b>
                <small>
                  <span style={{ color: colors[row.source] }}>
                    {row.source}
                  </span>{" "}
                  · <Description row={row} now={flight.stamp} />
                </small>
              </span>
              {row.uid === chosen?.uid ? (
                <Navigation size={16} />
              ) : (
                <ChevronRight size={16} />
              )}
            </button>
          ))}
        </div>
      </aside>
      <Instruments data={data} flight={flight} show={show} />
      {!published && (
        <More dialog={dialog} data={data} flight={flight}>
          {children}
        </More>
      )}
    </main>
  );
}
