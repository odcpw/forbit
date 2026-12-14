import React, { useState } from "react";
import { get, fmt, stamp } from "./shared";

const bands = ["g", "r", "z", "W1", "W2"];
const pct = (x) => (x * 100).toFixed(2) + "%";
function Photometry({ row }) {
  const peak = Math.max(...row.flux);
  return (
    <div className="spectrum">
      <b>
        {row.kind} {row.sub} · redshift {row.z.toPrecision(4)}
      </b>
      <p>Measured flux density · nanomaggies ± one standard error</p>
      {bands.map((k, i) => (
        <div key={k}>
          <b>{k}</b>
          <span>
            <i style={{ width: (100 * row.flux[i]) / peak + "%" }} />
          </span>
          <small>
            {row.flux[i].toPrecision(4)} ±{" "}
            {(1 / Math.sqrt(row.ivar[i])).toPrecision(2)}
          </small>
        </div>
      ))}
    </div>
  );
}
function Record({ row: r }) {
  return (
    <article className="colourRecord">
      <b>{r.key}</b>
      <p>
        Field {r.field} · RA {r.ra.toFixed(5)}° · Dec {r.dec.toFixed(5)}°<br />
        Processed {stamp(r.received)} UTC
      </p>
      {r.reasons.length === 0 && (
        <p>
          No flagged contrast. Some measurements may lack enough peers to score.
        </p>
      )}
      {r.reasons.map((s) => (
        <p key={s.metric}>
          <b>
            {s.metric} · {s.score.toFixed(1)}× scatter
          </b>
          <br />
          Measured {s.value.toFixed(3)} {s.unit} · peer median{" "}
          {s.center.toFixed(3)} {s.unit} · {fmt(s.peers)} peers from {s.fields}{" "}
          fields.
        </p>
      ))}
      {r.desi && <Photometry row={r.desi} />}
      <h4>Linked measurements</h4>
      {Object.entries(r.members).map(([name, x]) => (
        <div key={name} className="researchLine">
          <b>
            {name} · {x.id}
          </b>
          <span>
            {name === r.key.split(":")[0] ? "Anchor" : x.arcsec + "″ away"}
          </span>
        </div>
      ))}
      {Object.entries(r.apertures || {}).map(([name, x]) => (
        <p key={name}>
          {name} at the target position ·{" "}
          {x.reason ||
            x.rows[0].data.mean_contrast_mjy_sr.toPrecision(3) +
              " MJy/sr relative to local sky at " +
              x.wavelength_um.toFixed(3) +
              " μm"}
          . Context only.
        </p>
      ))}
      {r.nearby.map((x) => (
        <p key={x.source + x.id}>
          Excluded · {x.source} {x.id} · {x.arcsec}″ away · {x.reason}.
        </p>
      ))}
      <div className="flightLinks">
        {r.can_replay && (
          <a
            href={"/api/colour-kit?field=" + r.field + "&row=" + r.index}
            download
          >
            Replay score ↓
          </a>
        )}
        {r.raw && (
          <a href={"/api/wavelength-kit?field=" + r.field} download>
            Raw field ↓
          </a>
        )}
        <a
          href={"/api/colours?key=" + encodeURIComponent(r.key)}
          target="_blank"
          rel="noreferrer"
        >
          Record JSON ↗
        </a>
      </div>
    </article>
  );
}
function Study({ d }) {
  return (
    <details>
      <summary>Blind colour study · {d.final ? "closed" : "sealed"}</summary>
      <p>
        Locked {stamp(d.start)} UTC. Each phase uses separate sky fields, evenly
        split between DESI bright and dark observations.
      </p>
      {Object.entries({
        fit: "Reference",
        calibration: "Thresholds",
        test: "Fresh test",
      }).map(([k, label]) => {
        const n = d.counts[k].bright + d.counts[k].dark;
        return (
          <div key={k}>
            <div className="researchLine">
              <b>{label}</b>
              <span>
                {n} / {d.goals[k]} fields
              </span>
            </div>
            <progress max={d.goals[k]} value={n} />
          </div>
        );
      })}
      <p>
        We compare matched peers with a class-wide baseline using injected
        brightness changes and unchanged measurements. Only the five-band DESI
        method is under test. Any promotion requires independent review.
      </p>
      {d.final && (
        <>
          <p>
            Baseline → matched peers · recovery{" "}
            {d.final.recovery.map(pct).join(" → ")} · unchanged alert rate{" "}
            {d.final.background.map(pct).join(" → ")} ·{" "}
            {d.final.eligible_for_review
              ? "Eligible for manual review"
              : "Held for research"}
            .
          </p>
          <a href="/api/colour-kit?study=closed" download>
            Download closed study and original FITS tables ↓
          </a>
        </>
      )}
      <code>{d.version}</code>
    </details>
  );
}
function Panel({ data: d }) {
  const [key, setKey] = useState(""),
    [selected, setSelected] = useState(null),
    [pending, setPending] = useState(false),
    [error, setError] = useState(false);
  async function find(value) {
    if (pending || value.trim().length < 2) return;
    setKey(value);
    setError(false);
    setSelected(null);
    setPending(true);
    try {
      setSelected(
        await get("/api/colours?key=" + encodeURIComponent(value.trim())),
      );
    } catch {
      setError(true);
    } finally {
      setPending(false);
    }
  }
  if (!d.totals) return <p>{d.state} · results withheld.</p>;
  const t = d.totals;
  return (
    <>
      <p>
        {d.stale ? "Last known state" : d.state} · {stamp(d.stamp)} UTC
      </p>
      <div className="colourStats">
        {[
          [t.objects, "Records"],
          [t.linked, "Cross-linked"],
          [t.flagged, "Flagged"],
        ].map(([n, title]) => (
          <div key={title}>
            <b>{fmt(n)}</b>
            {title}
          </div>
        ))}
      </div>
      <p>
        {fmt(t.fields)} open fields · {fmt(t.rejected)} links excluded. Counts
        include repeat visits. Flags show unusual measurements and carry no
        discovery probability.
      </p>
      <Study d={d} />
      <details>
        <summary>Coverage by measurement</summary>
        <p>
          At least 32 peers from three other fields are required. Counts below
          refer to individual comparisons. Different telescope beams, observing
          dates and source motion can mimic unusual colours.
        </p>
        <div className="activityRows">
          {Object.entries(d.channels).map(([k, [n, m, h]]) => (
            <div key={k}>
              <span>{k}</span>
              <b>
                {fmt(m)} / {fmt(n)} scored
              </b>
              <small>{fmt(h)} flagged</small>
            </div>
          ))}
        </div>
      </details>
      <h4>Look up an object</h4>
      <form
        className="colourLookup"
        onSubmit={(e) => {
          e.preventDefault();
          find(key);
        }}
      >
        <input
          type="search"
          aria-label="Catalogue identifier"
          placeholder="Enter an exact catalogue ID"
          autoComplete="off"
          maxLength={180}
          value={key}
          onChange={(e) => setKey(e.target.value)}
        />
        <button disabled={key.trim().length < 2 || pending}>Look up</button>
      </form>
      {pending && <p role="status">Loading measurements…</p>}
      {error && <p role="alert">Lookup failed. Please retry.</p>}
      {selected?.visits.length === 0 && (
        <p>No matching ID in the retained open fields.</p>
      )}
      {selected?.visits.map((row) => (
        <Record key={row.field + "-" + row.index} row={row} />
      ))}
      <h4>Exploratory flags</h4>
      <p>
        Choose an object to see its evidence above. Scores compare a measurement
        with the peer median in units of estimated scatter. Up to three examples
        per channel.
      </p>
      <div className="colourChoices">
        {d.examples.map((x) => (
          <button
            key={x.key}
            disabled={pending}
            onClick={(e) => {
              find(x.key);
              e.currentTarget
                .closest(".colourBrowser")
                .querySelector("form")
                .scrollIntoView({ block: "center" });
            }}
          >
            <span>
              {x.key}
              <small>
                {x.reasons[0].channel} · {x.reasons[0].metric}
              </small>
            </span>
            <b>{x.reasons[0].score.toFixed(1)}×</b>
          </button>
        ))}
      </div>
    </>
  );
}
export default function Colours() {
  const [data, setData] = useState(null),
    [msg, setMsg] = useState("");
  async function load() {
    setMsg("Loading…");
    try {
      setData(await get("/api/colours"));
      setMsg("");
    } catch {
      setMsg(
        "Cannot refresh the detector. Any visible counts are from the previous update.",
      );
    }
  }
  return (
    <details
      className="colourBrowser"
      onToggle={(e) => {
        if (e.target === e.currentTarget && e.target.open) load();
      }}
    >
      <summary>Object search and anomaly scores</summary>
      <button className="sample" style={{ float: "right" }} onClick={load}>
        Refresh
      </button>
      {msg && <p role="status">{msg}</p>}
      {data && <Panel data={data} />}
    </details>
  );
}
