import React, { useEffect, useState } from "react";
import { Radio, ScanLine, MapPin, ArrowUpRight, Crosshair } from "lucide-react";
import { fmt, get, safeUrl, stamp } from "./shared";
import "./fresh.css";

function age(t, now) {
  if (!t) return "Awaiting data";
  return duration(Math.floor((Date.parse(now) - Date.parse(t)) / 60000));
}
function duration(m) {
  if (m < 1) return "<1 min";
  if (m < 60) return m + " min";
  if (m < 1440) return Math.floor(m / 60) + "h " + (m % 60) + "m";
  return Math.floor(m / 1440) + "d " + Math.floor((m % 1440) / 60) + "h";
}
const names = {
  ZTF: "ZTF · ALeRCE",
  Rubin: "Rubin · Fink",
  TICA: "TESS · TICA",
};
const desc = {
  ZTF: "asteroid alerts",
  Rubin: "faint trails",
  TICA: "image strips",
};
const label = (t) => "C" + t.cam + " · CCD " + t.ccd;
const coords = (r) => r.ra.toFixed(5) + "° / " + r.dec.toFixed(5) + "°";
const assessment = (r) =>
  r.check_doc
    ? r.check_doc.matches[0]?.name || "No close match"
    : r.companion
      ? "Motion link"
      : r.score
        ? "Prioritized"
        : "Low priority";

function Source({ id, feed, now }) {
  const arrivals = feed?.arrival;
  const stale =
    !feed?.success ||
    feed.error ||
    Date.parse(now) - Date.parse(feed.success) >
      (id === "TICA" ? 2400 : 300) * 1000;
  return (
    <article className="panel">
      <div className="freshHead">
        <strong>{names[id]}</strong>
        <span className={stale ? "stale" : "accent"}>
          {stale ? "Check feed" : "Polling"}
        </span>
      </div>
      <div className="age">
        {age(feed?.observed, now)} <small>observation age</small>
      </div>
      <p>
        {fmt(feed?.total)} {desc[id]} ·{" "}
        {id === "TICA"
          ? fmt(feed?.measured) + " measured"
          : fmt(feed?.day) + " observed in 24h"}
      </p>
      <small>
        Last success {feed?.success ? stamp(feed.success) : "pending"}
      </small>
      {arrivals && (
        <p>
          {arrivals.receipts ? (
            <>
              {fmt(arrivals.receipts)} received in 24h ·{" "}
              {((100 * arrivals.within15) / arrivals.receipts).toFixed(1)}%
              within 15 min
              <br />
              <small>
                Age at receipt · median {duration(Math.round(arrivals.median))}{" "}
                · 90th percentile {duration(Math.round(arrivals.p90))}
              </small>
            </>
          ) : (
            <span className="stale">No new alerts in this filter in 24h</span>
          )}
        </p>
      )}
      {feed?.error && <p className="stale">{feed.error}</p>}
    </article>
  );
}

function Detector({ tile: t, map }) {
  const run = t?.run;
  if (!t) return <p>Waiting for the first detector.</p>;
  return (
    <div className="detector">
      <div className="freshHead">
        <h2>{label(t)}</h2>
        {run && (
          <a
            className="link"
            target="_blank"
            rel="noreferrer"
            href={"/api/tile?id=" + run.digest}
          >
            Evidence <ArrowUpRight size={16} />
          </a>
        )}
      </div>
      <p>
        {stamp(t.start)?.slice(0, 16)} – {stamp(t.observed)?.slice(0, 16)} UTC
      </p>
      <div className="tileMetrics">
        {[
          [t.measured, "Frames measured"],
          [run?.stars, "Curves screened"],
          [run?.leads.length, "Periodic leads"],
        ].map(([v, k]) => (
          <div key={k}>
            <b>{v == null ? "—" : fmt(v)}</b>
            <small>{k}</small>
          </div>
        ))}
      </div>
      {run ? (
        <>
          <p>
            Latest GPU screen used {fmt(run.frames)} frames and{" "}
            {fmt(run.periods)} periods per curve. {run.seconds.toFixed(2)} s
            with CPU checks.
          </p>
          {run.leads.map((l) => (
            <button
              className="peak"
              key={l.index}
              onClick={() =>
                map({
                  id: "tile-" + run.digest + "-" + l.index,
                  source: "TESS",
                  name:
                    "Sector " + t.sector + " · " + label(t) + " · " + l.index,
                  ra: l.ra,
                  dec: l.dec,
                  status: "Periodic lead",
                  tile: run.digest,
                  observed: t.observed,
                  pending: true,
                  fresh: true,
                })
              }
            >
              <MapPin size={16} /> {l.period.toFixed(5)} d · {fmt(l.depth_ppm)}{" "}
              ppm · {l.events.length} dips
              {l.previous
                ? " · prior " + l.previous.toFixed(5) + " d"
                : " · new to screen"}
              <ArrowUpRight size={16} />
            </button>
          ))}
          <details>
            <summary>Replay and compare</summary>
            {run.prior && (
              <p>
                <a
                  className="link"
                  target="_blank"
                  rel="noreferrer"
                  href={"/api/tile?id=" + run.prior.digest}
                >
                  Previous screen · {run.prior.frames} frames ·{" "}
                  {run.prior.leads} leads ↗
                </a>
                These searches share data. Repetition here measures stability
                only.
              </p>
            )}
            <code>~/.local/opt/forbit/verify {run.digest.slice(0, 12)}</code>
          </details>
        </>
      ) : (
        <p>
          Screening begins with at least 56 measured frames spanning more than
          three days.
        </p>
      )}
      {t.ra != null && (
        <button
          className="link fieldLink"
          onClick={() =>
            map({
              id: "tile-" + t.sector + "-" + t.cam + "-" + t.ccd,
              source: "TESS",
              name: "Sector " + t.sector + " · " + label(t),
              status: "Reference star",
              ra: t.ra,
              dec: t.dec,
              observed: t.observed,
              pending: true,
              fresh: true,
              tile: run?.digest,
            })
          }
        >
          <Crosshair size={16} /> Locate reference star
        </button>
      )}
    </div>
  );
}

function Alerts({ data, map }) {
  const [filter, setFilter] = useState("Reviewed");
  const rows = data.alerts
    .filter((r) =>
      filter === "Reviewed" ? r.check_doc || r.companion : r.feed === filter,
    )
    .sort((a, b) => b.observed.localeCompare(a.observed));
  return (
    <section className="panel movingFeed">
      <div className="freshHead">
        <h2>
          <Radio size={21} /> Moving objects
        </h2>
        <div className="freshFilters">
          {["Reviewed", "ZTF", "Rubin"].map((x) => (
            <button
              key={x}
              onClick={() => setFilter(x)}
              aria-pressed={x === filter}
            >
              {x}
            </button>
          ))}
        </div>
      </div>
      <p>
        Selected alerts from public brokers. A SkyBoT search checks the recorded
        position and time. Unmatched detections can include known objects and
        artifacts.
      </p>
      {data.feeds.SkyBoT?.error && (
        <p className="stale">
          Catalogue checks delayed · {data.feeds.SkyBoT.error}
        </p>
      )}
      <div className="alertCols columnLabels">
        <span>Alert</span>
        <span>Observed UTC</span>
        <span>Received UTC</span>
        <span>SkyBoT / queue</span>
        <span>Position</span>
      </div>
      {rows.slice(0, 16).map((r) => (
        <div className="freshItem" key={r.feed + r.id}>
          <details>
            <summary className="alertCols">
              <span>
                {r.feed} · {r.id}
              </span>
              <span>{stamp(r.observed)}</span>
              <span>{stamp(r.received)}</span>
              <span className={r.check_doc?.matches.length ? "" : "stale"}>
                {assessment(r)}
              </span>
            </summary>
            <div className="freshDetails">
              <p>
                Received {stamp(r.received)} UTC · RA / Dec {coords(r)} ·{" "}
                {r.feed === "Rubin" ? "Reliability" : "Broker score"}{" "}
                {r.quality.toFixed(3)}{" "}
                {r.companion
                  ? " · Possible link to " +
                    r.companion.filter((id) => id !== r.id).join(", ")
                  : ""}
              </p>
              <p>Record SHA-256 · {r.digest}</p>
              {safeUrl(r.check_doc?.url) && (
                <a
                  className="link"
                  target="_blank"
                  rel="noreferrer"
                  href={safeUrl(r.check_doc.url)}
                >
                  SkyBoT check ↗
                </a>
              )}
              <pre>{JSON.stringify(r.raw, null, 2)}</pre>
            </div>
          </details>
          <button
            className="mapAlert"
            aria-label={"Map " + r.id}
            onClick={() =>
              map({
                id: "alert-" + r.id,
                ra: r.ra,
                dec: r.dec,
                name: r.id,
                source: r.feed,
                status: assessment(r),
                observed: r.observed,
                pending: true,
                fresh: true,
              })
            }
          >
            <MapPin size={17} /> Map
          </button>
        </div>
      ))}
      {!rows.length && <p>Waiting for {filter.toLowerCase()} observations.</p>}
    </section>
  );
}

export default function Fresh({ tick, map }) {
  const [data, setData] = useState(null),
    [error, setError] = useState(false),
    [selection, setSelection] = useState(null);
  useEffect(() => {
    const ctrl = new AbortController();
    get("/api/fresh", ctrl.signal)
      .then((d) => {
        setData(d);
        setError(false);
      })
      .catch(() => {
        if (!ctrl.signal.aborted) setError(true);
      });
    return () => ctrl.abort();
  }, [tick]);
  if (!data)
    return (
      <main className="empty">
        {error
          ? "Fresh observations unavailable. Retrying…"
          : "Reading recent observations…"}
      </main>
    );
  const { tiles, feeds } = data;
  const delivery = feeds.TICA?.detail;
  const selected = tiles.find((t) => label(t) === selection) || tiles[0];
  return (
    <main className="subpage fresh">
      <h1>Fresh sky</h1>
      <p>
        Newest observations in the station sample. All times in UTC. Public
        alerts and preliminary signals require verification. Age at receipt
        starts at the observation and includes older alerts added later.
      </p>
      {error && (
        <div className="alert" role="alert">
          Refresh failed. Showing data from {stamp(data.stamp)}.
        </div>
      )}
      <div className="freshSources">
        {["ZTF", "Rubin", "TICA"].map((id) => (
          <Source key={id} id={id} feed={feeds[id]} now={data.stamp} />
        ))}
      </div>
      <section className="panel tessFeed">
        <div>
          <h2>
            <ScanLine size={21} /> TESS sector {selected?.sector}
          </h2>
          <p>
            {feeds.TICA?.detail?.phase} · 80 rows per detector. Taller bars mark
            more measured frames.
          </p>
          {delivery?.pending && (
            <p>
              {delivery.matched} of {delivery.detectors} checked detectors at
              their newest listed exposure · {delivery.pending.recent} recent
              gaps · {fmt(delivery.pending.backfill)} older gaps.
              {delivery.detectors < 16 && " Some archive listings are missing."}
              <br />
              {fmt(delivery.remaining)} transfers left in the rolling budget.
              {delivery.next_credit &&
                ` Next credit at ${stamp(delivery.next_credit)} UTC.`}
            </p>
          )}
          <div className="detectors">
            {[...tiles]
              .sort((a, b) => a.cam - b.cam || a.ccd - b.ccd)
              .map((t) => (
                <button
                  key={label(t)}
                  aria-label={label(t)}
                  title={label(t) + " · " + t.measured + " frames"}
                  aria-pressed={selected === t}
                  onClick={() => setSelection(label(t))}
                >
                  <i
                    style={{
                      height:
                        Math.max(
                          2,
                          Math.sqrt(
                            t.measured / Math.max(1, tiles[0].measured),
                          ) * 75,
                        ) + "%",
                    }}
                  />
                  <b>{t.ccd}</b>
                </button>
              ))}
          </div>
          <div className="cams">
            {[1, 2, 3, 4].map((x) => (
              <span key={x}>Camera {x}</span>
            ))}
          </div>
          <small>
            Last transfer {stamp(feeds.TICA?.last_download)} · archive modified{" "}
            {stamp(feeds.TICA?.modified)}
          </small>
          {feeds.Photometry?.error && (
            <p className="stale">{feeds.Photometry.error}</p>
          )}
        </div>
        <Detector tile={selected} map={map} />
      </section>
      <Alerts data={data} map={map} />
    </main>
  );
}
