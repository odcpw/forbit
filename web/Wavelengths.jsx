import React, { useState } from "react";
import { fmt, get, stamp } from "./shared";
import Colours from "./Colours";

const mb = (bytes) => (bytes / 1e6).toFixed(1);

function Field({ field: f }) {
  const sources = f.products.filter((p) => p.usable).length;
  return (
    <details>
      <summary>
        {f.kind} · {f.tag} · {fmt(f.matches)} positional matches
      </summary>
      <p>
        RA {f.ra.toFixed(5)}° · Dec {f.dec.toFixed(5)}° · {stamp(f.closed)} UTC
        <br />
        {sources} of {f.products.length} returned tables or images have usable
        data. A field can close with gaps. Missing archives give no evidence for
        or against a source.
      </p>
      {f.samples.map((s) => (
        <p key={s.source}>
          <b>{s.source}</b> ·{" "}
          {s.reason ||
            `${s.contrast.toPrecision(3)} MJy/sr relative to local sky at ${s.wavelength.toFixed(3)} μm`}
          .
          {!s.reason &&
            " One image sample cannot establish an infrared excess."}
        </p>
      ))}
      <p>
        {f.products
          .map(
            (p) =>
              p.source + " " + fmt(p.usable) + (p.capped ? " (row limit)" : ""),
          )
          .join(" · ")}
      </p>
      {f.comparisons.length > 0 && (
        <details>
          <summary>Compare with shifted positions</summary>
          <p>
            We move positions 45″ east, west, north and south. Each row compares
            the uncorrected position count with the four shifted counts, using
            positions that stay inside the search area. Gaps and crowding can
            affect these counts. They give no calibrated probability.
          </p>
          <div className="activityRows">
            {f.comparisons.map((g) => (
              <div key={g.left + g.right}>
                <span>
                  {g.left} / {g.right} · {g.radius}″
                </span>
                <b>
                  {g.count} nearby · {g.ambiguous} ambiguous
                </b>
                <small>
                  {g.tested
                    ? `${g.centered} vs ${g.shifted.join(" / ")} · ${g.tested} tested`
                    : "No comparable area"}
                  {g.capped ? " · capped" : ""}
                </small>
              </div>
            ))}
          </div>
        </details>
      )}
      <a href={"/api/wavelength-kit?field=" + f.id} download>
        Download field {f.id} with raw data and replay script ↓
      </a>
    </details>
  );
}

export default function Wavelengths() {
  const [data, setData] = useState(null),
    [state, setState] = useState("");
  async function refresh() {
    if (state === "Loading…") return;
    setState("Loading…");
    try {
      setData(await get("/api/wavelengths"));
      setState("");
    } catch {
      setState(
        "Refresh failed. Any counts below are from the previous update.",
      );
    }
  }
  return (
    <section className="scienceHistory">
      <h3>Multiwavelength fields</h3>
      <Colours />
      <details
        onToggle={(e) => {
          if (e.target === e.currentTarget && e.currentTarget.open) refresh();
        }}
      >
        <summary>Browse surveys and download evidence</summary>
        <div className="researchLine">
          <b>{data && `${fmt(data.closed)} fields closed · ${data.state}`}</b>
          <button className="sample" type="button" onClick={refresh}>
            Refresh
          </button>
        </div>
        {state && <p role="status">{state}</p>}
        {data && (
          <>
            <p>
              {stamp(data.stamp)} UTC · {mb(data.bytes24)} MB of{" "}
              {fmt(data.limit24 / 1e6)} MB transferred in 24 h · {mb(data.used)}{" "}
              MB of {fmt(data.limit / 1e6)} MB stored.
            </p>
            <p>
              Totals include reference fields. Several rows can describe the
              same object. A positional match alone cannot establish identity.
            </p>
            <div className="activityRows">
              {Object.entries(data.services).map(([name, x]) => (
                <div key={name}>
                  <span>{name}</span>
                  <b>
                    {x.received
                      ? `${fmt(x.rows)} of ${fmt(x.received)} usable`
                      : x.fields
                        ? "No rows returned"
                        : "Awaiting data"}
                  </b>
                  <small>
                    {x.error
                      ? x.retry && Date.parse(x.retry) > Date.now()
                        ? "Retry after " + stamp(x.retry) + " UTC"
                        : "Retry pending"
                      : fmt(x.fields) + (x.fields === 1 ? " field" : " fields")}
                  </small>
                </div>
              ))}
            </div>
            <h4>Recent open fields</h4>
            <p>
              Pending, calibration and blind test fields stay hidden. Reference
              fields check the software on known sky positions. Survey fields
              sample DESI and existing catalogue positions. Save a field before
              it rotates out of the cache.
            </p>
            {data.fields.length ? (
              data.fields.map((f) => <Field field={f} key={f.id} />)
            ) : (
              <p>No open fields available yet.</p>
            )}
          </>
        )}
      </details>
    </section>
  );
}
