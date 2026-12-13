import React, { useEffect, useState } from "react";
import {
  ArrowUpRight,
  Download,
  LockKeyhole,
  Orbit,
  Radar,
  SunDim,
  Telescope,
  Users,
} from "lucide-react";
import { fmt, get, stamp } from "./shared";
import "./lab.css";

const lanes = {
  Controls: "Reference checks",
  Companions: "Dark companions",
  Infrared: "Infrared",
  Fading: "Fading stars",
  TESS: "TESS",
  Kepler: "Kepler",
  Motion: "Moving objects",
};
const status = {
  reference: "Reference",
  review: "Needs review",
  excluded: "Screened out",
  incomplete: "On hold",
};

function Feed({ lane, data, icon: Icon, onClick, active }) {
  const f = data.feeds.find((item) => item.lane === lane);
  if (!f) return null;
  const problem = f.failure || f.problem;
  return (
    <button className="panel lab-feed" aria-pressed={active} onClick={onClick}>
      <span>
        <Icon size={19} />
        {lanes[lane]}
      </span>
      <strong>
        {fmt(f.examined)} <small>{lane === "TESS" ? "targets" : "rows"}</small>
      </strong>
      <span className={problem ? "lab-warn" : ""}>
        {fmt(f.pending)} queued
        {problem &&
          " · " +
            [
              f.failure ? "archive error" : "",
              f.retry ? f.retry + " deferred" : "",
            ]
              .filter(Boolean)
              .join(", ")}
      </span>
    </button>
  );
}

function Evidence({ item, map }) {
  const [report, setReport] = useState(null);
  const [failed, setFailed] = useState(false);
  const [attempt, setAttempt] = useState(0);
  const url = "/api/review?id=" + encodeURIComponent(item.digest);
  useEffect(() => {
    const ctrl = new AbortController();
    setReport(null);
    setFailed(false);
    get(url, ctrl.signal)
      .then(setReport)
      .catch(() => {
        if (!ctrl.signal.aborted) setFailed(true);
      });
    return () => ctrl.abort();
  }, [url, attempt]);
  if (!report)
    return (
      <div className="panel" role="status">
        <p>{failed ? "Packet unavailable." : "Loading evidence…"}</p>
        {failed && (
          <button onClick={() => setAttempt((n) => n + 1)}>Retry</button>
        )}
      </div>
    );
  const { evidence: e, review } = report;
  const row = e.row || e.lead || e.track || e;
  const fit = e.solution;
  const point = e.check?.central;
  return (
    <article className="panel lab-detail">
      <div className="lab-line">
        <span className="lab-kicker">
          {lanes[report.program]} / {status[item.state]}
        </span>
        <span>{stamp(item.stamp)} UTC</span>
      </div>
      <h2>{item.target}</h2>
      <p>
        {item.summary}{" "}
        {e.control && " · Author status " + e.control.author_status}
      </p>
      {fit && (
        <>
          <div className="lab-fit">
            {fit.models.slice(0, 2).map((m, i) => (
              <div key={i}>
                <small>{i ? "Alternative" : "Best fit"}</small>
                <strong>{fmt(m.days)} d</strong>
                <span>χ² {fmt(m.chi2)}</span>
              </div>
            ))}
            <div>
              <small>Separation</small>
              <strong>Δχ² {fmt(fit.delta_chi2)}</strong>
              <span>{fit.visits} visits</span>
            </div>
          </div>
          <p>
            {fit.grid.toLocaleString("en-US")} trial frequencies ·{" "}
            {fmt(fit.span_days)} days observed. The comparison depends on the
            assumed errors and the periods searched.
          </p>
        </>
      )}
      {point && (
        <div className="lab-fit">
          {["A", "B"].map((k) => (
            <div key={k}>
              <small>W3 half {k}</small>
              <strong>{fmt(point[k].point)} σ</strong>
              <span>Point source fit</span>
            </div>
          ))}
          <div>
            <small>Above 3 σ</small>
            <strong>
              {e.check.above_three.point} / {e.check.variants}
            </strong>
            <span>Correlated variants</span>
          </div>
        </div>
      )}
      {e.assessment && (
        <p>
          Dark companion model · {e.assessment.mass_solar} M☉ from the
          catalogue, {e.assessment.stressed_solar} M☉ under adverse assumptions.{" "}
          {e.assessment.flags.join(" · ")}
        </p>
      )}
      {e.expectation_met != null && (
        <p>
          <span className={e.expectation_met ? "accent" : "lab-warn"}>
            {e.expectation_met
              ? "Expected result reproduced"
              : "Reference check failed"}
          </span>{" "}
          · These examples informed the method.
        </p>
      )}
      {e.cutout && (
        <p>
          {e.cutout.unused != null ? (
            <>
              {fmt(e.cutout.unused)} unused cadences ·{" "}
              {e.cutout.windows?.length || 0} sampled events
              {e.cutout.depth_ppm &&
                " · " + e.cutout.depth_ppm.map(fmt).join(" / ") + " ppm"}
            </>
          ) : (
            <>
              {e.cutout.status}
              {e.cutout.clean != null &&
                " · " + fmt(e.cutout.clean) + " clean cadences"}
            </>
          )}
        </p>
      )}
      {e.prior?.vsx?.length > 0 && (
        <p className="lab-warn">
          VSX lists {e.prior.vsx[0].name} ({e.prior.vsx[0].kind}) at{" "}
          {e.prior.vsx[0].separation_arcsec}″. Source attribution remains open.
        </p>
      )}
      {e.prior?.variable_types?.length > 0 && (
        <p className="lab-warn">
          SIMBAD flags {e.prior.variable_types[0].main_id} (
          {e.prior.variable_types[0].otype}) in this field. The origin of the
          signal needs checking.
        </p>
      )}
      {e.history && (
        <div>
          {Object.entries(e.history).map(([sector, h]) => (
            <p key={sector}>
              Sector {sector} ·{" "}
              {h.sinusoid_days
                ? "strongest sinusoidal period " + h.sinusoid_days + " d"
                : h.status}
            </p>
          ))}
          <p>
            Earlier sectors were refitted. Only the unused cadences above used a
            fixed prediction.
          </p>
        </div>
      )}
      {e.gaia && (
        <p>
          {e.gaia.g.nights} nights in Gaia G · {e.asas_sn.nights} nights in
          ASAS-SN g
        </p>
      )}
      {e.color_mag && (
        <p>
          W2 − W3 of {e.color_mag} mag ·{" "}
          {e.counterpart ? "Isolated Gaia match" : "Identity unresolved"}. The
          color alone cannot establish an excess.
        </p>
      )}
      {e.vetting && (
        <>
          <h3>Binary and blend checks</h3>
          <p>
            {
              {
                clear:
                  "No repeated warning in these checks. Other evidence still matters.",
                flagged: "A warning repeated across both observing windows.",
                incomplete: "Insufficient data to complete both checks.",
              }[e.vetting.state]
            }
          </p>
          {e.vetting.secondary?.phase != null && (
            <p>
              Second dip tested at phase {e.vetting.secondary.phase.toFixed(3)}.
              Early and late signal-to-noise ratios were{" "}
              {e.vetting.secondary.early?.snr ?? "—"} and{" "}
              {e.vetting.secondary.late?.snr ?? "—"}.
            </p>
          )}
          {e.vetting.apertures && (
            <div className="lab-fit">
              {["early", "late"].map((window) => {
                const v = e.vetting.apertures[window];
                return (
                  <div key={window}>
                    <small>
                      {window === "early" ? "Early" : "Late"} · depth in ppm
                    </small>
                    <strong>{v ? fmt(v.psf_ppm) : "—"} PSF</strong>
                    <span>{v ? fmt(v.sap_ppm) : "—"} wide aperture</span>
                  </div>
                );
              })}
            </div>
          )}
        </>
      )}
      <h3>Review route</h3>
      <div>
        {review.channel}{" "}
        {review.guide && (
          <a
            className="link"
            href={review.guide}
            rel="noreferrer"
            target="_blank"
          >
            Guidance <ArrowUpRight size={15} />
          </a>
        )}
      </div>
      <ul>
        {review.holds.map((reason) => (
          <li key={reason}>{reason}</li>
        ))}
      </ul>
      <div className="lab-actions">
        <a download={"forbit-" + item.digest.slice(0, 12) + ".json"} href={url}>
          <Download size={16} /> Evidence
        </a>
        {item.task && (
          <a
            download={"orbit-" + item.target + ".zip"}
            href={"/api/volunteer?id=" + encodeURIComponent(item.digest)}
          >
            <Users size={16} /> Volunteer kit
          </a>
        )}
        {row.ra !== "" &&
          row.dec !== "" &&
          row.ra != null &&
          row.dec != null &&
          Number.isFinite(+row.ra) &&
          Number.isFinite(+row.dec) && (
            <button
              onClick={() =>
                map({
                  id: "lab-" + item.digest,
                  ra: +row.ra,
                  dec: +row.dec,
                  name: item.target,
                  source: report.program.toLowerCase(),
                  status: item.summary,
                  review: 0,
                  pending: true,
                  fresh: true,
                  lab: true,
                })
              }
            >
              <Telescope size={16} /> Sky map
            </button>
          )}
      </div>
      <details>
        <summary>Measurements and provenance</summary>
        <pre>{JSON.stringify(report, null, 2)}</pre>
      </details>
    </article>
  );
}

export default function Lab({ tick, map }) {
  const [data, setData] = useState(null),
    [err, setErr] = useState(false);
  const [lane, setLane] = useState("Controls"),
    [selected, setSelected] = useState("ELG-27");
  useEffect(() => {
    const ctrl = new AbortController();
    get("/api/lab", ctrl.signal)
      .then((r) => {
        setData(r);
        setErr(false);
      })
      .catch(() => {
        if (!ctrl.signal.aborted) setErr(true);
      });
    return () => ctrl.abort();
  }, [tick]);
  if (!data)
    return (
      <main className="subpage">
        <h1>Discovery lab</h1>
        <p>
          {err ? "Lab unavailable. Retrying…" : "Reading the private queue…"}
        </p>
      </main>
    );
  const r = data.rolling,
    rows = data.reports[lane];
  const feed = data.feeds.find((f) => f.lane === lane);
  const item = rows.find((x) => x.target === selected) || rows[0];
  const open = (name) => {
    setSelected(null);
    setLane(name);
  };
  const stale =
    !data.last_review ||
    Date.parse(data.stamp) - Date.parse(data.last_review) > 600000;
  const total = (name) =>
    data.counts.filter((v) => v.lane === name).reduce((a, b) => a + b.n, 0);
  return (
    <main className="subpage lab">
      <div className="lab-line">
        <h1>Discovery lab</h1>
        <span className="lab-lock">
          <LockKeyhole size={15} /> Private · Sending disabled
        </span>
      </div>
      <p>
        Last 24 hours · {fmt(r.screened)} Kepler stars searched, {fmt(r.recent)}{" "}
        in the last hour · {fmt(r.fields)} ZTF fields · {fmt(r.alerts)} alerts
        received
      </p>
      {(err || stale) && (
        <div className="alert" role="alert">
          {err
            ? "Update failed. Showing the last snapshot."
            : "Evidence refresh delayed."}{" "}
          Last review {stamp(data.last_review) || "pending"} UTC
        </div>
      )}
      <div className="lab-feeds">
        {[
          ["Companions", Orbit],
          ["Infrared", Radar],
          ["Fading", SunDim],
          ["TESS", Telescope],
        ].map(([name, icon]) => (
          <Feed
            key={name}
            lane={name}
            active={name === lane}
            data={data}
            icon={icon}
            onClick={() => open(name)}
          />
        ))}
      </div>
      <div className="lab-line">
        <h2>Evidence queue</h2>
        <span>Queue refresh {stamp(data.last_review) || "pending"} UTC</span>
      </div>
      <div className="lab-tabs">
        {Object.keys(lanes).map((k) => (
          <button key={k} onClick={() => open(k)} aria-pressed={lane === k}>
            {lanes[k]} <b>{total(k)}</b>
          </button>
        ))}
      </div>
      {feed && (feed.problem || feed.failure) && (
        <p role="status" className="lab-warn">
          {feed.failure || feed.problem} · Automatic retry scheduled. Missing
          evidence keeps a result on hold.
        </p>
      )}
      <div className="lab-grid">
        <div className="panel lab-list">
          {lane === "Controls" && (
            <p>
              {rows.length} checks from {Object.keys(data.registry).length}{" "}
              reported objects
            </p>
          )}
          {total(lane) > rows.length && (
            <p>
              Showing {rows.length} of {total(lane)} · Review first
            </p>
          )}
          {rows.map((v) => (
            <button
              key={v.digest}
              onClick={() => setSelected(v.target)}
              aria-pressed={item === v}
            >
              <span>{v.target}</span>
              <small>{v.summary}</small>
            </button>
          ))}
          {!rows.length && <p>Awaiting completed checks.</p>}
        </div>
        {item ? (
          <Evidence key={item.digest} item={item} map={map} />
        ) : (
          <div className="panel">
            <h2>{lanes[lane]}</h2>
            {lane === "Companions" ? (
              <>
                <p>
                  Shortlisted by mass sensitivity and image quality. Each source
                  needs a scan for alternative orbits using the individual Gaia
                  measurements.
                </p>
                {data.pending.map((v) => (
                  <div key={v.target} className="lab-pending">
                    <span>{v.target}</span>{" "}
                    {v.period != null &&
                      v.period !== "" &&
                      Number.isFinite(+v.period) &&
                      (+v.period).toFixed(2) + " d · "}
                    {v.attempts ? "Retry pending" : "Queued"}
                  </div>
                ))}
              </>
            ) : (
              <p>This program has no completed evidence packets yet.</p>
            )}
          </div>
        )}
      </div>
      <details className="panel">
        <summary>
          Volunteer computing · {data.returns} distinct results reproduced
        </summary>
        <p>
          Choose an orbit in Reference checks and download a volunteer kit. It
          contains one public Gaia visit table and a single CPU task that runs
          offline with Python, NumPy and SciPy. Return only the result file to
          the organizer. The station repeats the computation and counts a
          matching task once. Agreement checks the calculation. Independent
          observations are still required.
        </p>
      </details>
      <details className="panel">
        <summary>
          All {Object.keys(data.registry).length} ELG entries · original
          authors’ classifications
        </summary>
        <p>
          These labels come from the{" "}
          <a
            className="link"
            target="_blank"
            rel="noreferrer"
            href="https://github.com/pharaouk/elg-discoveries/tree/e7979cab7d6e7055d04fdad2d736f58349cc0229"
          >
            source register ↗
          </a>
          . Only entries with an evidence packet have been assessed here.
        </p>
        {Object.entries(data.registry).map(([k, v]) => (
          <div className="lab-pending" key={k}>
            <span>{k}</span>
            {v.author_status} · {v.source_id || v.folder}
          </div>
        ))}
      </details>
    </main>
  );
}
