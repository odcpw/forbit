import React, { useState } from "react";
import { get, stamp } from "./shared";
function Curve({ samples, column, color }) {
  const y = samples.map((s) => s[column]),
    lo = Math.min(...y),
    hi = Math.max(...y),
    x = samples.map((s) => s[0]);
  return (
    <svg
      viewBox="0 0 450 58"
      role="img"
      aria-label={column === 1 ? "Processed brightness" : "Aperture brightness"}
    >
      <polyline
        stroke={color}
        strokeWidth="1.5"
        fill="none"
        points={y
          .map((v, i) =>
            [
              4 + (442 * (x[i] - x[0])) / (x.at(-1) - x[0] || 1),
              54 - (50 * (v - lo)) / (hi - lo || 1),
            ].join(","),
          )
          .join(" ")}
      />
    </svg>
  );
}
function Case({ row }) {
  const d = row.record,
    c = d.correction;
  return (
    <details>
      <summary>
        {d.name || row.key} · {row.kind}{" "}
        {d.events?.length > 0 ? "· isolated change" : ""}
      </summary>
      <p>
        {stamp(row.stamp)} UTC · exploratory only. No calibrated individual
        false-alarm probability.
      </p>
      {d.gaia && (
        <p>
          {d.gaia} · {d.bucket} · {d.aliases?.length || 0} nearby period
          matches.
        </p>
      )}
      {c && (
        <p>
          K2 roll correction{" "}
          {c.applied ? "used for this replay" : "declined on early noise"}.
          Later scatter before and after the proposed correction{" "}
          {c.late.before_ppm.toFixed(1)} → {c.late.after_ppm.toFixed(1)} ppm.{" "}
          {d.roll_alias && "Possible roll harmonic."}
        </p>
      )}
      {d.events?.map((e, i) => (
        <section key={i}>
          <p>
            BKJD {e.day.toFixed(4)} · {e.shape} · {(24 * e.width).toFixed(1)} h
            · filter score {e.contrast.toFixed(2)}. {e.concurrent} other flagged
            stars with the same sign near this time. Check for common artifacts.
          </p>
          {e.samples?.length > 1 && (
            <>
              <small>
                Processed flux and aperture flux · independent scales
              </small>
              <Curve samples={e.samples} column={1} color="#79e8fc" />
              <Curve samples={e.samples} column={2} color="#ffc171" />
            </>
          )}
        </section>
      ))}
      {row.kind === "track" && (
        <p>
          {d.arcsec_hour.toFixed(2)} arcsec/h · fit residual{" "}
          {d.residual.toFixed(2)} arcsec over {d.span_hours.toFixed(2)} h.
          Requires independent ephemeris checks.
        </p>
      )}
      {row.kind === "pair" && (
        <p>
          Rubin and ZTF positions are {d.other.arcsec} arcsec apart. Identity
          remains unverified.
        </p>
      )}
      {d.sky?.map((l) => (
        <div key={l.target}>
          <p>
            {l.target} · {l.arcsec} arcsec from the packet coordinates.{" "}
            {l.summary} {l.stamp && "· " + stamp(l.stamp) + " UTC"}
          </p>
          {l.simbad?.length > 0 ? (
            <p>
              SIMBAD near the catalogue position{" "}
              {l.radius && "(within " + l.radius + " arcsec)"} ·{" "}
              {l.simbad
                .map(
                  (s) =>
                    s.main_id +
                    " (" +
                    (s.otype === "EB*" ? "eclipsing binary" : s.otype) +
                    ")",
                )
                .join(", ")}
              . Check the epoch and proper motion before assigning identity.
            </p>
          ) : (
            <p>
              No verified SIMBAD counterpart in this record. Novelty remains
              unresolved.
            </p>
          )}
        </div>
      ))}
      {d.crosscheck && (
        <p>
          Available checks · {Object.keys(d.crosscheck).join(", ")}. See the
          evidence file for the catalogue rows and provenance.
        </p>
      )}
      {d.broker && (
        <p>
          {d.broker.length} matching broker records. Check for duplicate
          detections from the same exposure.
        </p>
      )}
      <a
        download="exploratory-evidence.json"
        href={
          "data:application/json;charset=utf-8," +
          encodeURIComponent(JSON.stringify(row, null, 2))
        }
      >
        Download evidence and method hash ↓
      </a>
      <code>{row.digest}</code>
    </details>
  );
}
export default function Exploration() {
  const [rows, set] = useState(null);
  return (
    <details
      onToggle={(e) => {
        if (e.currentTarget.open)
          get("/api/exploratory")
            .then(set)
            .catch(() => set(false));
      }}
    >
      <summary>Inspect exploratory observations</summary>
      <p>
        Up to ten records per search, ordered by filter contrast or match score.
        No candidate has been promoted by this search.
      </p>
      {!rows?.length ? (
        <p>
          {rows === false
            ? "Could not read the exploratory archive."
            : rows
              ? "No records yet."
              : "Reading observations…"}
        </p>
      ) : (
        rows.map((row) => <Case row={row} key={row.kind + row.key} />)
      )}
    </details>
  );
}
