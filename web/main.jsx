import React, { useState, useEffect, useRef } from "react";
import { createRoot } from "react-dom/client";
import {
  ArrowUpRight,
  ChevronLeft,
  ChevronRight,
  X,
  ScanLine,
  Download,
  Search,
  MapPin,
  ExternalLink,
  Check,
  Activity,
  AlertTriangle,
  Satellite,
} from "lucide-react";
import "./style.css";
import Planet from "./Planet";
import Atlas from "./Atlas";
import Stars from "./Stars";
import Fresh from "./Fresh";
import Lab from "./Lab";
import { fmt, stamp, get, Stamp } from "./shared";

const pages = [
  "Observatory",
  "Sky map",
  "Search log",
  "Follow-up",
  "Stars",
  "Fresh sky",
  "Lab",
];
const names = ["home", "map", "log", "follow", "stars", "fresh", "lab"];
const pretty = (s) => (s === "kepler" ? "Kepler" : "ZTF");
function Clock({ utc }) {
  const [now, setNow] = useState(Date.now());
  useEffect(() => {
    const t = setInterval(() => setNow(Date.now()), 1000);
    return () => clearInterval(t);
  }, []);
  return (
    <span className="clock">
      UTC &nbsp;{stamp(new Date(now).toISOString())}
    </span>
  );
}

function Plot({ points, color = "#61f3d3", label, unit = "ppm" }) {
  const values = points.filter((x) => x != null),
    hi = Math.max(...values),
    lo = Math.min(...values);
  const arr = points.map((p, i) =>
    p == null
      ? null
      : [(i / (points.length - 1)) * 500, 7 + ((hi - p) / (hi - lo || 1)) * 63],
  );
  return (
    <div className="plot" aria-label={label} role="img">
      <div className="axis">
        <span>{Math.round(hi)}</span>
        <span>{unit}</span>
        <span>{Math.round(lo)}</span>
      </div>
      <svg viewBox="0 0 500 78" preserveAspectRatio="none">
        <defs>
          <linearGradient id={unit + color.slice(1)} x2="0" y2="1">
            <stop stopColor={color} stopOpacity=".14" />
            <stop offset="100%" stopColor={color} stopOpacity=".005" />
          </linearGradient>
        </defs>
        {[7, 39, 70].map((y) => (
          <path
            key={y}
            d={"M0 " + y + "H500"}
            stroke="#59869f33"
            strokeDasharray="3 6"
          />
        ))}
        <path
          d={"M0 78 L" + arr.filter(Boolean).join(" L") + " L500 78 Z"}
          fill={"url(#" + unit + color.slice(1) + ")"}
        />
        <path
          d={arr
            .map((p, i) => (p ? (arr[i - 1] ? "L" : "M") + p : ""))
            .join(" ")}
          fill="none"
          stroke={color}
          strokeWidth="2"
          vectorEffect="non-scaling-stroke"
          strokeLinejoin="round"
        />
      </svg>
    </div>
  );
}
function Panel({ data, index, open }) {
  const star = index === 0,
    source = star ? "kepler" : "ztf",
    lane = data.lanes[source],
    chart = data.curves[index],
    stats = data.stats;
  const metrics = star
    ? [
        ["Ranked", fmt(data.catalog.eligible)],
        ["GPU scans", fmt(stats.scans)],
        ["Last minute", fmt(stats.first.last_minute)],
      ]
    : [
        ["Field visits", fmt(stats.fields)],
        ["Tracks", fmt(stats.tracks)],
        ["Retries", lane.retries],
      ];
  return (
    <section className="panel">
      <div className="panelTitle">
        <i className={lane.live ? "dot" : "dot amber"} />
        <h2>{pretty(source)}</h2>
        <span>
          {star
            ? "Transit search · GPU " + (stats.load ?? "—") + "%"
            : "Moving object search"}
        </span>
      </div>
      <button className="caption" onClick={() => open(data.controls[index].id)}>
        {star
          ? "TrES-2 b · Later Kepler observations folded at " +
            chart.period.toFixed(4) +
            " days"
          : "Asteroid 85008 · Brightness across a ZTF image cutout"}{" "}
        <ArrowUpRight size={14} />
      </button>
      <div className="plotline">
        <Plot
          points={chart.data}
          color={star ? "#64f5d3" : "#ffca78"}
          unit={star ? "ppm" : "level"}
          label={
            star
              ? "Folded relative flux in parts per million"
              : "Scaled brightness along central row, 0 to 255"
          }
        />
        <dl>
          {metrics.map(([title, value]) => (
            <div key={title}>
              <dt>{title}</dt>
              <dd>{value}</dd>
            </div>
          ))}
        </dl>
      </div>
      <footer>
        <span>{lane.target || (star ? "KBONUS-BKG" : "Palomar · I41")}</span>
        <span
          className={
            "pulse " +
            (["Processing", "Calibrating", "Fetching"].includes(lane.state) &&
            lane.live
              ? "working"
              : "")
          }
        />
        <b
          className={
            lane.live && lane.state !== "Retry scheduled" ? "" : "warn"
          }
        >
          {lane.live ? lane.state : "Offline"}
        </b>
      </footer>
    </section>
  );
}

function SearchLog({
  home = false,
  review = false,
  source,
  setSource,
  onRun,
  navigate,
  tick,
  query,
  setQuery,
}) {
  const [offset, setOffset] = useState(0),
    [list, setList] = useState(null),
    [error, setError] = useState(false);
  const limit = home ? 6 : 20;
  useEffect(() => setOffset(0), [source, query, review]);
  useEffect(() => {
    const ctrl = new AbortController(),
      params = new URLSearchParams({
        limit,
        offset,
        review: review ? 1 : 0,
        source: review ? "" : source,
        q: home || review ? "" : query,
      });
    const id = setTimeout(
      () =>
        get("/api/log?" + params, ctrl.signal)
          .then((r) => {
            setList(r);
            setError(false);
          })
          .catch(() => {
            if (!ctrl.signal.aborted) setError(true);
          }),
      home ? 0 : 120,
    );
    return () => {
      clearTimeout(id);
      ctrl.abort();
    };
  }, [tick, source, query, offset, review]);
  return (
    <section className="log panel">
      <div className="logbar">
        <h2>
          {home
            ? "Recent observations"
            : review
              ? "Signals for review"
              : "Observations"}
        </h2>
        {!review && (
          <select
            aria-label="Filter by source"
            value={source}
            onChange={(e) => setSource(e.target.value)}
          >
            <option value="">All sources</option>
            <option value="kepler">Kepler</option>
            <option value="ztf">ZTF</option>
          </select>
        )}
        {home ? (
          <button className="link" onClick={() => navigate(2)}>
            View all <ArrowUpRight size={16} />
          </button>
        ) : (
          !review && (
            <label className="search">
              <Search size={16} />
              <input
                type="search"
                aria-label="Search reports"
                placeholder="KIC, date, asteroid or run ID"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
              />
            </label>
          )
        )}
      </div>
      <div className="row labels">
        <span>Name</span>
        <span>Source</span>
        <span>Period / tracks</span>
        <span>Status</span>
        <span>Processed (UTC)</span>
      </div>
      {error ? (
        <p role="alert">The search log is unavailable. Retrying…</p>
      ) : !list ? (
        <p>Reading observation log…</p>
      ) : !list.rows.length ? (
        <p>
          {review
            ? "No signals currently need review."
            : "No observations match this search."}
        </p>
      ) : (
        list.rows.map((r) => (
          <button key={r.id} className="row entry" onClick={() => onRun(r.id)}>
            <span>{r.name}</span>
            <span>{pretty(r.source)}</span>
            <span className="gold">
              {r.period
                ? r.period.toFixed(6) + " d"
                : r.source === "kepler"
                  ? "—"
                  : r.tracks + " tracks"}
            </span>
            <span>
              <span
                className={
                  "pill " +
                  (r.review || r.lead
                    ? "yellow"
                    : r.status === "Reported target" ||
                        r.tracks ||
                        r.status === "Catalog overlap"
                      ? "green"
                      : "")
                }
              >
                {r.lead ? "GPU lead" : r.status}
              </span>
            </span>
            <span>{stamp(r.stamp)}</span>
            <ChevronRight size={15} />
          </button>
        ))
      )}
      {!home && list && (offset > 0 || list.more) && (
        <div className="pagination">
          <button
            disabled={offset === 0}
            onClick={() => setOffset(offset - limit)}
          >
            <ChevronLeft size={15} /> Previous
          </button>
          Page {offset / limit + 1}
          <button
            disabled={!list.more}
            onClick={() => setOffset(offset + limit)}
          >
            Next <ChevronRight size={15} />
          </button>
        </div>
      )}
    </section>
  );
}

function Detail({ id, close, onMap, tick }) {
  const [doc, setDoc] = useState(null),
    [error, setError] = useState(false),
    [ix, setIx] = useState(0);
  const modal = useRef();
  useEffect(() => {
    const d = modal.current;
    d.showModal();
    return () => d.close();
  }, []);
  useEffect(() => {
    const ctrl = new AbortController();
    get("/api/run?id=" + id, ctrl.signal)
      .then((x) => {
        setDoc(x);
        setError(false);
      })
      .catch(() => {
        if (!ctrl.signal.aborted) setError(true);
      });
    return () => ctrl.abort();
  }, [id, tick]);
  const r = doc?.result,
    checks = doc?.checks,
    tc = checks?.tess?.result,
    px = checks?.pixel?.result,
    gpu = checks?.gpu?.result,
    track = r?.tracks?.[ix];
  const arcs = checks?.orbits?.result.arcs.filter((a) => a.track === ix) || [];
  const ra = r?.ra ?? doc?.params.ra,
    dec = r?.dec ?? doc?.params.dec;
  const stage =
    r?.status === "Needs review" || checks?.gpu?.on_board || r?.unmatched;
  return (
    <dialog
      ref={modal}
      aria-label="Observation details"
      onCancel={close}
      onClick={(e) => {
        if (e.target === modal.current) close();
      }}
    >
      <div className="detail">
        <button
          className="circle close"
          aria-label="Close details"
          onClick={close}
        >
          <X />
        </button>
        {error ? (
          <p role="alert">Couldn’t open the report.</p>
        ) : !doc ? (
          <p>Opening evidence…</p>
        ) : (
          <>
            <div className="eyebrow">
              {r.kind === "Motion" ? "ZTF · Palomar" : "Kepler · KBONUS-BKG"}
            </div>
            <h2>{r.title}</h2>
            <div className="mono muted">
              RA {ra.toFixed(6)}° &nbsp; Dec {dec.toFixed(6)}°
            </div>
            <div className="actions">
              <button
                className="primary"
                onClick={() =>
                  onMap({
                    id,
                    ra,
                    dec,
                    source: r.kind === "Motion" ? "ztf" : "kepler",
                    name: r.title,
                    status: r.status,
                    index: ix,
                  })
                }
              >
                <MapPin size={16} />
                Show on map
              </button>
              {r.kic && (
                <a href={"#stars/" + r.kic} onClick={close}>
                  Star profile <ArrowUpRight size={16} />
                </a>
              )}
              <a href={"/api/run?id=" + id} download={id + ".json"}>
                <Download size={16} />
                Report JSON
              </a>
            </div>
            <p>
              <b className={stage ? "warn" : "accent"}>
                {checks?.gpu?.on_board ? "GPU lead · " : ""}
                {r.status}
              </b>{" "}
              · {stamp(doc.created)} UTC
            </p>
            {r.screen && (
              <p>
                First pass · {fmt(r.trials)} trial periods.{" "}
                {r.masked
                  ? "A second pass hid the primary signal in the early data."
                  : ""}{" "}
                Only the stitched light curve was read. No full catalogue or
                pixel checks at this stage.{" "}
                {r.status === "GPU rejected"
                  ? "Replay requires the original archive download."
                  : ""}
              </p>
            )}
            {r.period && (
              <>
                <div className="numbers">
                  {[
                    ["Period", r.period.toFixed(6) + " d"],
                    ["Duration", r.hours.toFixed(2) + " h"],
                    ["Later S/N", r.holdout.snr ?? "—"],
                  ].map(([t, n]) => (
                    <div key={t}>
                      {t}
                      <b>{n}</b>
                    </div>
                  ))}
                </div>
                <h3>Early fit and later observations</h3>
                <Plot points={r.early_plot} label="Early flux" />
                <Plot points={r.late_plot} color="#ffc576" label="Later flux" />
                <p>
                  Each curve spans two transit durations on either side of the
                  predicted center. The later data show{" "}
                  {r.holdout.positive ?? 0} positive dips in {r.holdout.n}{" "}
                  usable windows.
                </p>
                {r.matches?.length > 0 && (
                  <p>
                    Catalogue matches ·{" "}
                    {r.matches.map((x) => x.name).join(", ")}
                  </p>
                )}
                {r.reported_target && (
                  <p>Previously reported by {r.reported_target}.</p>
                )}
                {r.flags?.length > 0 && (
                  <p className="warn">{r.flags.join(" · ")}</p>
                )}
                {r.harmonic_early > 0 && (
                  <p className="warn">
                    A sine wave fits the early observations better than a
                    box-shaped dip.
                  </p>
                )}
                {r.secondary?.snr >= 3 && (
                  <p className="warn">
                    Check the secondary dip (S/N {r.secondary.snr}).
                  </p>
                )}
                {checks.screen && (
                  <p>
                    First pass · {checks.screen.result.path || "Direct"} ·{" "}
                    {checks.screen.result.period?.toFixed(6)} days ·{" "}
                    {checks.screen.result.status}
                  </p>
                )}
                {gpu && (
                  <>
                    <h3>RTX 3090 · {fmt(gpu.trials)} trial periods</h3>
                    <p>
                      CPU refit of the GPU search gives{" "}
                      {gpu.best.period.toFixed(6)} d. Later S/N{" "}
                      {gpu.holdout.snr ?? "—"}.{" "}
                      {gpu.agrees
                        ? "Both searches agree within 0.05%."
                        : "The searches favor different periods."}{" "}
                      Both use the same Kepler data.
                      {checks.shape_gpu?.result.flags.length > 0 && (
                        <span className="gold">
                          {" "}
                          Alternate period flagged ·{" "}
                          {checks.shape_gpu.result.flags.join(" · ")}.
                        </span>
                      )}
                    </p>
                  </>
                )}
              </>
            )}
            {r.kind === "Kepler" && !r.period && <p>{r.flags.join(" · ")}</p>}
            {(px || checks.pixel_gpu) && (
              <>
                <h3>Kepler difference imaging</h3>
                {[px, checks.pixel_gpu?.result].filter(Boolean).map((p, i) => (
                  <React.Fragment key={i}>
                    <p>
                      {p === px ? "Primary" : "GPU"} period · Quarter{" "}
                      {p.quarter} · {p.events} usable windows
                    </p>
                    <div className="pixels">
                      <figure>
                        <Stamp pixels={p.image} />
                        <figcaption>Median flux</figcaption>
                      </figure>
                      <figure>
                        <Stamp pixels={p.difference} center={p.target} />
                        <figcaption>Outside minus inside</figcaption>
                      </figure>
                    </div>
                    <p>
                      {p.covered
                        ? "Gold marks the predicted location. The estimated center of the dip is " +
                          (p.offset ?? "—") +
                          "″ away."
                        : "The target is outside the measured pixels. Localization is inconclusive."}{" "}
                      Blending and pointing errors can shift this estimate.
                    </p>
                    {p.quarters?.map((q, i) => (
                      <div className="mono muted" key={i}>
                        KIC {q.kic || r.original_target} · Q{q.quarter} ·{" "}
                        {q.covered
                          ? (q.offset ?? "—") + "″ offset"
                          : "Outside aperture"}{" "}
                        · {q.events} windows
                      </div>
                    ))}
                  </React.Fragment>
                ))}
              </>
            )}
            {[tc, checks.tess_gpu?.result].filter(Boolean).map((t, i) => (
              <React.Fragment key={i}>
                <h3>
                  TESS {t.sector ? "· Sector " + t.sector : ""}{" "}
                  {t === tc ? "" : "· GPU period"}
                </h3>
                <p>
                  {t.reason ||
                    "Fixed timing check on " +
                      t.n +
                      " windows. Aperture depth " +
                      (t.depth ?? "—") +
                      " ppm, S/N " +
                      (t.snr ?? "—") +
                      ". The aperture can include nearby stars."}
                </p>
              </React.Fragment>
            ))}
            {r.frames && (
              <>
                <h3>
                  {r.frames.length} exposures · {r.tracks.length} tracks
                </h3>
                <div className="trackChoices">
                  {r.tracks.map((t, i) => (
                    <button
                      className={i === ix ? "active" : ""}
                      key={i}
                      onClick={() => setIx(i)}
                    >
                      {t.matches[0]?.name.split(" ")[0] || "Track " + (i + 1)}
                    </button>
                  ))}
                </div>
                {track && (
                  <>
                    <h3>
                      {track.matches[0]?.name || "Unmatched track"} ·{" "}
                      {Math.hypot(track.east, track.north).toFixed(2)}″/h
                    </h3>
                    <div className="stamps">
                      {track.observations.map((a, i) => (
                        <div key={i}>
                          <Stamp pixels={a.stamp} />
                          <small>{a.utc.slice(11, 19)}</small>
                        </div>
                      ))}
                    </div>
                    <p>
                      Individual frames are centered and scaled separately. Fit
                      RMS {track.rms}″.{" "}
                      {track.matches.length
                        ? "JPL offset " + track.matches[0].arcsec + "″."
                        : "Check for catalogue gaps and artifacts."}{" "}
                      {checks.sky
                        ? "SkyBoT · " +
                          (checks.sky.result.matches[ix]?.[0]?.name ||
                            "No nearby match")
                        : ""}
                    </p>
                    {arcs.map((a) => (
                      <div key={a.other}>
                        <h3>Preliminary fit · {a.other.slice(0, 12)}</h3>
                        <p>
                          {a.fit.positions} positions over {a.fit.nights} UTC
                          dates. RMS {a.fit.best.rms}″ · a {a.fit.best.au} AU ·
                          e {a.fit.best.ecc}. Short arcs can admit multiple
                          orbits.{" "}
                          {a.other.startsWith("MPC")
                            ? "This is a known-object control."
                            : "Linkage is provisional."}
                        </p>
                      </div>
                    ))}
                  </>
                )}
              </>
            )}
            <h3>Provenance</h3>
            <p className="mono break">{id}</p>
            <details>
              <summary>Archive files and checksums</summary>
              {Object.entries(doc.inputs).map(([key, item]) => (
                <p key={key}>
                  <a href={item.url} target="_blank" rel="noreferrer">
                    {key} ↗
                  </a>
                  <br />
                  <small className="mono break">
                    {item.sha256}{" "}
                    {item.range ? "· first " + fmt(item.bytes) + " bytes" : ""}
                  </small>
                </p>
              ))}
            </details>
            <p>
              {r.screen
                ? "Verify the screen on the 3090. A rejected curve is fetched again by its saved range and hash."
                : "On the 3090, replay the original measurements and verify supporting checks offline."}
            </p>
            <code>~/.local/opt/forbit/verify {id.slice(0, 12)}</code>
          </>
        )}
      </div>
    </dialog>
  );
}

function App() {
  const parse = () =>
    Math.max(0, names.indexOf(location.hash.slice(1).split("/")[0]));
  const [page, setPage] = useState(parse),
    [source, setSource] = useState(""),
    [query, setQuery] = useState(""),
    [id, setId] = useState(null);
  const [data, setData] = useState(null),
    [error, setError] = useState(false),
    [seen, setSeen] = useState(() => {
      try {
        return localStorage.getItem("forbit-seen") || "";
      } catch {
        return "";
      }
    }),
    [init, setInit] = useState(null);
  useEffect(() => {
    const onHash = () => {
      const next = parse();
      setPage(next);
      if (next !== 1) setInit(null);
      setId(
        location.hash.match(/^#(?:follow|log)\/([a-f0-9]{64})$/)?.[1] || null,
      );
      if (!location.hash.startsWith("#stars/")) window.scrollTo(0, 0);
    };
    onHash();
    window.addEventListener("hashchange", onHash);
    let alive = true;
    async function poll() {
      if (document.hidden) return;
      try {
        const r = await get("/api/state", AbortSignal.timeout(10000));
        if (alive) {
          setData(r);
          setError(false);
        }
      } catch {
        if (alive) setError(true);
      }
    }
    const onVisible = () => {
      if (!document.hidden) poll();
    };
    document.addEventListener("visibilitychange", onVisible);
    poll();
    const h = setInterval(poll, 15000);
    return () => {
      alive = false;
      clearInterval(h);
      document.removeEventListener("visibilitychange", onVisible);
      window.removeEventListener("hashchange", onHash);
    };
  }, []);
  function navigate(p) {
    setId(null);
    location.hash = names[p];
    setPage(p);
  }
  function map(row) {
    setInit(row);
    navigate(1);
  }
  if (!data)
    return (
      <main className="empty">
        <img src="/orbit.svg" alt="" />
        <h2>
          {error
            ? "Observatory unavailable. Retrying…"
            : "Connecting to the observatory…"}
        </h2>
      </main>
    );
  const live = Object.values(data.lanes).every((x) => x.live) && !error,
    s = data.stats,
    tick = data.utc;
  const props = {
    source,
    setSource,
    query,
    setQuery,
    navigate,
    tick,
    onRun: setId,
  };
  return (
    <>
      <header>
        <a href="#home" className="logo">
          <img src="/orbit.svg" alt="" />
          fOrbit
        </a>
        <nav>
          {pages.map((x, i) => (
            <a
              key={x}
              href={"#" + names[i]}
              aria-current={page === i ? "page" : undefined}
            >
              <span className="longName">{x}</span>
              <span className="shortName">
                {["Home", "Map", "Log", "Review", "Stars", "Fresh", "Lab"][i]}
              </span>
              {i === 4 && data.notice > seen && (
                <i className="unread" title="New archive updates" />
              )}
            </a>
          ))}
        </nav>
        <div className="health">
          <i className={"dot " + (live ? "" : "amber")} />
          {live ? "Workers online" : error ? "Disconnected" : "Check workers"}
          <Clock />
        </div>
      </header>
      {error && (
        <div className="alert" role="alert">
          Connection lost. Last update {stamp(data.utc)} UTC. Retrying…
        </div>
      )}
      {page === 0 ? (
        <>
          <div className="hero">
            <Planet />
            <div className="copy">
              <h1>Observatory</h1>
              <p>Searching for transits and moving objects.</p>
              <div className="kpis">
                {[
                  [s.stars, "Stars screened", 2],
                  [s.tracks, "Tracks linked", 1],
                  [s.pending + s.leads, "Awaiting review", 3],
                ].map(([n, label, p]) => (
                  <button
                    key={p}
                    onClick={() => {
                      if (p === 2) {
                        setSource("kepler");
                        setQuery("");
                      }
                      navigate(p);
                    }}
                  >
                    <b>{fmt(n)}</b>
                    {label}
                  </button>
                ))}
              </div>
            </div>
          </div>
          <main className="dashboard">
            <div className="panels">
              <Panel data={data} index={0} open={setId} />
              <Panel data={data} index={1} open={setId} />
            </div>
            <SearchLog home {...props} />
          </main>
        </>
      ) : page === 6 ? (
        <Lab tick={tick} map={map} />
      ) : page === 5 ? (
        <Fresh tick={tick} map={map} />
      ) : page === 4 ? (
        <Stars
          tick={tick}
          onMap={map}
          onRun={setId}
          Plot={Plot}
          notice={data.notice}
          seen={seen}
          markRead={(stamp) => {
            setSeen(stamp);
            try {
              localStorage.setItem("forbit-seen", stamp);
            } catch {}
          }}
        />
      ) : page === 1 ? (
        <Atlas
          initial={
            location.hash === "#map/coverage"
              ? data.controls[2] || data.controls[0]
              : init || data.controls[1] || data.controls[0]
          }
          key={init?.id || "default"}
          onRun={setId}
          tick={tick}
        />
      ) : (
        <main className="subpage">
          <h1>{pages[page]}</h1>
          <p>
            {page === 2
              ? "Search the archive by star, asteroid, observation date or run ID."
              : "Review signals and compare them with known objects. A flagged signal still needs independent checks."}
          </p>
          {page === 2 ? (
            <>
              <SearchLog key="log" {...props} />
              <section className="panel workers">
                <h2>Station activity</h2>
                <div className="numbers load">
                  <div>
                    RTX 3090 · past minute
                    <b>
                      {s.load ?? "—"}% · {s.watts ?? "—"} W
                    </b>
                  </div>
                  <div>
                    First pass · past hour<b>{fmt(s.first.last_hour)} stars</b>
                  </div>
                  <div>
                    Full reviews requested
                    <b>
                      {s.first.promoted - s.first.audits} + {s.first.audits}{" "}
                      audits
                    </b>
                  </div>
                </div>
                {Object.entries(data.lanes).map(([k, v]) => (
                  <div key={k}>
                    <i className={"dot " + (!v.live ? "amber" : "")} />
                    <b>
                      {
                        {
                          alerts: "Live alerts",
                          tiles: "TESS photometry",
                          tica: "TESS images",
                          lab: "Discovery lab",
                          watch: "Discovery Watch",
                          survey: "Coverage index",
                          buffer: "Download reserve",
                          calibrate: "Physical controls",
                          evidence: "Predictive checks",
                          stack: "Slow motion",
                          confirm: "CPU review",
                          gpu: "GPU recheck",
                          kepler: "GPU first pass",
                          ztf: "ZTF",
                          vet: "Follow-up",
                          orbits: "Orbit fitting",
                        }[k] || k
                      }
                    </b>
                    <span>{v.live ? v.state : "Offline"}</span>
                    <span>{v.target}</span>
                    <span>{v.retries} deferred</span>
                  </div>
                ))}
                <p>
                  {fmt(s.first.processed)} GPU-first screens ·{" "}
                  {fmt(s.first.promoted - s.first.audits)} sent for review ·{" "}
                  {fmt(s.first.audits)} audits · {fmt(s.trials)} science period
                  trials · {data.free} GiB free on 3090
                </p>
                <h3>Calibration only</h3>
                <p>
                  {fmt(s.calibration.recovered)} of{" "}
                  {fmt(s.calibration.injected)} artificial periods appeared
                  among the six strongest peaks.{" "}
                  {fmt(s.calibration.inverted_passed)} of{" "}
                  {fmt(s.calibration.tests - s.calibration.injected)} inverted
                  controls passed the filter. These tests use modified data and
                  are excluded from the observation log.
                </p>
              </section>
            </>
          ) : (
            <>
              <SearchLog key="follow" review {...props} />
              <section className="panel refs">
                <h2>Reference observations</h2>
                {data.controls.map((r, i) => (
                  <button key={r.id} onClick={() => setId(r.id)}>
                    <b>{r.name}</b>
                    <span>
                      {
                        [
                          "TrES-2 b · known planet",
                          "85008 and four other known asteroids",
                          "Previously reported transit signal",
                          "Previously reported transit signal",
                        ][i]
                      }
                    </span>
                    <ArrowUpRight size={18} />
                  </button>
                ))}
              </section>
            </>
          )}
        </main>
      )}
      {id && (
        <Detail
          id={id}
          key={id}
          tick={tick}
          close={() => {
            setId(null);
            if (/^#(?:follow|log)\//.test(location.hash))
              history.replaceState(null, "", "#" + names[page]);
          }}
          onMap={map}
        />
      )}
    </>
  );
}
class ErrorBoundary extends React.Component {
  constructor(props) {
    super(props);
    this.state = { error: null };
  }
  static getDerivedStateFromError(error) {
    return { error };
  }
  render() {
    if (this.state.error)
      return (
        <main className="empty" role="alert">
          <h2>Observatory view hit an unexpected error.</h2>
          <p>Reload the page or switch sections to recover.</p>
          <button onClick={() => this.setState({ error: null })}>Retry</button>
        </main>
      );
    return this.props.children;
  }
}
createRoot(document.getElementById("root")).render(
  <ErrorBoundary>
    <App />
  </ErrorBoundary>,
);
