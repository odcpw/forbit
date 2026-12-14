import React from "react";
import { fmt, stamp } from "./shared";
const published = import.meta.env.MODE === "showcase";
export default function Ledger({ flight: f }) {
  const r = f?.research;
  if (!r) return <p>Research counters are temporarily unavailable.</p>;
  const batches = r.batches,
    v = r.comparison,
    t = r.tess,
    c = r.context;
  const sum = (k) => batches.reduce((n, b) => n + b[k], 0);
  const n = batches.length * (f.analysis?.batch ?? 64);
  const work = (name, w) => (
    <div key={name}>
      <span>{name}</span>
      <b>{w?.state ?? "Unknown"}</b>
      <small>{w?.stamp ? stamp(w.stamp) + " UTC" : "No update"}</small>
    </div>
  );
  return (
    <section className="scienceHistory">
      <h3>Blind comparison · {v.final ? "closed" : "sealed"}</h3>
      <div className="researchLine">
        <b>
          {fmt(v.completed)} / {fmt(v.goal)} stars
        </b>
        <span>Research only</span>
      </div>
      <progress value={v.completed || 0} max={v.goal || 3200} />
      <p>
        {v.state} · {fmt(v.skipped)} excluded for coverage. Both methods get one
        prediction per star. Later Kepler quarters test that prediction. The
        single planned analysis includes 2,200 injections and 3,200 control
        hosts.
      </p>
      <details>
        <summary>Decision rules and protocol</summary>
        <p>
          Locked {stamp(v.start)} UTC. The new method needs a gain of at least 3
          percentage points with a one-sided paired p-value of 0.01 or less. No
          increase in wrong periods or contaminant passes, no subgroup loss
          above 5 points and a 95% upper bound of 0.1% on control hosts with
          triggers. We independently replay raw inputs for discordant outcomes
          and a systematic sample. Every promotion requires manual review.
        </p>
        {v.version ===
          "2936bf4f1f726484fbb890c1ace6313b4b92a9a4d78ba8b6b8f7f7fd1176c348" && (
          <a
            href="https://forbit-observatory.odcpw.chatgpt.site/protocol.zip"
            download
          >
            Verify the locked protocol and scorer ↓
          </a>
        )}
        <code>{v.version}</code>
      </details>
      {v.final && (
        <p>
          Wins {v.final.wins} · losses {v.final.losses} · paired p{" "}
          {v.final.p.toPrecision(3)} · control upper bound{" "}
          {(100 * v.final.upper95).toFixed(3)}%.{" "}
          {v.final.eligible ? "Eligible for review" : "Gates failed"}.{" "}
          {!published && (
            <a download href="/api/closed-comparison">
              Download measurements and analysis ↓
            </a>
          )}
        </p>
      )}
      <h3>Earlier search · all closed batches</h3>
      <p>
        {fmt(n)} assigned stars · {fmt(sum("skipped"))} coverage skips. Original
        search recovered <b>{sum("baseline")}</b> injections. The alternative
        recovered <b>{sum("candidate")}</b>. Repeated looks are descriptive
        only. No promotion.
      </p>
      {batches.map((b) => (
        <details key={b.number}>
          <summary>
            Batch {b.number} · {b.baseline} vs {b.candidate} recovered ·{" "}
            {b.skipped} skipped
          </summary>
          <p>
            Closed {stamp(b.closed)} UTC. The alternative won {b.wins} pairs and
            lost {b.losses}. Paired p = {b.paired_p.toPrecision(3)}. {b.extra}{" "}
            hosts triggered only under the alternative on at least one control.
            This excludes shared triggers.
          </p>
          {b.checks && (
            <p>
              Original vs alternative, counting hosts in both methods. Control
              triggers {b.checks.baseline.triggers} vs{" "}
              {b.checks.candidate.triggers}. Incorrect recoveries{" "}
              {b.checks.baseline.wrong} vs {b.checks.candidate.wrong}, including
              simple aliases {b.checks.baseline.aliases} vs{" "}
              {b.checks.candidate.aliases}. The earlier methods could return
              different numbers of predictions.
            </p>
          )}
          {(!published || b.number <= 2) && (
            <a
              href={
                published
                  ? "/batch-" + b.number + ".zip"
                  : "/api/closed-batch?number=" + b.number
              }
              download
            >
              Download Python replay ↓
            </a>
          )}
          <code>{b.digest}</code>
        </details>
      ))}
      <h3>Survey noise audit · 14 December 2026</h3>
      <p>
        291,584 noise searches on 2,278 stars. Of 4,556 preselected random
        replays and 8,798 additional extreme replays, none passed the
        pre-catalogue vetoes. The random replays give a one-sided 95% upper
        bound of 0.1315% per host assuming independent stars. This applies to
        these noise models only.
      </p>
      <details>
        <summary>Reproduce the noise audit</summary>
        <p>
          The two noise models share stars. We count each star once and keep
          extreme draws out of the bound. The 550 held-out stars alone give a
          wider upper bound of 0.544%.
        </p>
        <a
          href="https://forbit-observatory.odcpw.chatgpt.site/audit.zip"
          download
        >
          Download anonymous measurements and Python scorer ↓
        </a>
        <code>
          50503b764672db3f005b66a6bca6d82dc1be29d93801e52df70cb3fc3e5ae5dd
        </code>
      </details>
      <h3>Survey coverage</h3>
      <p>
        {fmt(r.scanned)} of {fmt(r.total)} indexed Kepler targets screened (
        {((100 * r.scanned) / r.total).toFixed(1)}%). This measures catalogue
        coverage. Sensitivity varies with brightness, duration and observing
        gaps.
      </p>
      {t.sector && (
        <p>
          TESS sector {t.sector} · {t.matched} of {t.detectors} detector strips
          matched at the latest check. {t.state}.{" "}
          {t.remaining === 0 &&
            t.next &&
            "Next transfer credit " + stamp(t.next) + " UTC."}{" "}
          {t.error && "The last request reported an error."}
        </p>
      )}
      {c.stamp && (
        <>
          <h3>Exploratory searches</h3>
          <p>
            {fmt(c.curves)} stellar light curves including {fmt(c.k2)} K2
            replays. {fmt(c.events)} isolated excursions flagged for study.{" "}
            {fmt(c.packets)} public alerts checked, {fmt(c.pairs)} positional
            coincidences between surveys and {fmt(c.tracks)} possible motion
            tracks. {fmt(c.linked)} packets matched existing survey or catalogue
            records. These counts describe screening only.
          </p>
        </>
      )}
      <h3>Alert delivery · last hour</h3>
      {Object.entries(f.streams).map(([key, s]) => (
        <p key={key}>
          <b>{key === "ztf" ? "ZTF" : "Rubin"}</b> ·{" "}
          {s.hour == null || s.prompt == null
            ? "Counters unavailable"
            : fmt(s.prompt) +
              " within 60 seconds of publication, " +
              fmt(s.hour - s.prompt - s.undated) +
              " later, " +
              fmt(s.undated) +
              " with uncertain timing"}
          . {fmt(s.skipped)} skipped and {fmt(s.gaps)} gaps this session.{" "}
          {s.recentObservation &&
            "Newest observation received in this window " +
              stamp(s.recentObservation) +
              " UTC."}
        </p>
      ))}
      <p>
        Packet delay starts at broker publication. An old observation can arrive
        promptly. An object can produce many alerts.
      </p>
      <h3>Worker activity</h3>
      <div className="activityRows">
        {[
          ["Intake", r.kepler],
          ["K2", r.k2],
          ["Replay", r.analysis],
          ["Blind study", v],
          ["Exploration", c],
          ["TESS", t],
          ["ZTF", f.streams.ztf],
          ["Rubin", f.streams.rubin],
        ].map(([n, w]) => work(n, w))}
      </div>
      <details>
        <summary>Disk use and instrument scales</summary>
        <p>
          Database sizes in decimal GB. TICA has a separate transfer budget and
          sits outside the 45 GB replay cache.
        </p>
        {Object.entries(r.sizes).map(([key, size]) => (
          <div className="researchLine" key={key}>
            <span>{key.toUpperCase()}</span>
            <b>{(size / 1e9).toFixed(3)} GB</b>
          </div>
        ))}
        <p>
          GPU readings cover the entire card. Rate dials reach full scale at
          2,000 Kepler targets and 8,000 packets per hour. The numbers continue
          above full scale.
        </p>
      </details>
    </section>
  );
}
