import React, { useEffect, useState } from "react";
import { fmt, get, stamp } from "./shared";

const count = (number, noun) =>
  fmt(number) + " " + noun + (number === 1 ? "" : "s");

const names = {
  alternate: "Alternate periods",
  expanded: "Expanded pulse search",
  box: "Box pulses",
  "timing-primary": "Wider transit timing",
  "timing-masked": "Wider timing after masking",
};

function Signal({ item }) {
  const m = item.measurement,
    p = m.pulse || m.wide;
  const after = m.pulse ? p.later : p.holdout;
  return (
    <>
      <h4>
        {names[item.channel]} · {p.period.toFixed(6)} days
      </h4>
      {[
        ["Early", m.pulse ? p.early : p.training],
        ["Later", after],
      ].map(([when, fit]) => (
        <div key={when} className="researchLine">
          <b>
            {when} · {fmt(m.pulse ? fit.support : fit.positive)} of {fmt(fit.n)}
          </b>
          <span>
            {m.pulse
              ? "+" + Math.round(fit.amplitude * 1e6)
              : "−" + Math.round(fit.depth)}{" "}
            ppm · S/N {fit.snr.toFixed(1)}
          </span>
        </div>
      ))}
      <p>
        {m.pulse
          ? "Windows with a brightening in both flux measurements"
          : "Windows with a dip"}{" "}
        out of all usable predictions. Brightness changes are in parts per
        million.
      </p>
      {m.wide && <p>Original timing veto · {m.narrow.flags.join(", ")}</p>}
      {m.other_stage && (
        <p>
          {item.channel === "box" ? "Expanded search" : "Box search"} ·{" "}
          {m.other_stage}
        </p>
      )}
      {m.measured && (
        <p>Earlier search measured this on {stamp(m.measured)} UTC.</p>
      )}
    </>
  );
}

function Detail({ kic }) {
  const [row, setRow] = useState(null);
  useEffect(() => {
    const abort = new AbortController();
    get("/api/secondary?kic=" + kic, abort.signal)
      .then((data) => setRow(data.leads[0] || false))
      .catch(() => {
        if (!abort.signal.aborted) setRow(false);
      });
    return () => abort.abort();
  }, [kic]);
  if (!row)
    return (
      <p role="status">
        {row === null
          ? "Loading evidence…"
          : "Evidence unavailable. Refresh the list."}
      </p>
    );
  return (
    <article className="colourRecord">
      <b>
        KIC {kic}
        {row.gaia && " · " + row.gaia}
      </b>
      <p>
        {row.matches.length
          ? "Possible catalogue period or harmonic match. See the evidence file."
          : "No period match in the local links. The object could still be known."}
      </p>
      {row.evidence.map((item) => (
        <Signal key={item.channel + item.sha256} item={item} />
      ))}
      <p>
        Multiple methods can flag the same observations. Signal-to-noise (S/N)
        does not tell us the chance of discovery.
      </p>
      <div className="flightLinks">
        <a
          href={"#stars/" + kic}
          onClick={(e) => e.currentTarget.closest("dialog")?.close()}
        >
          Star record ↗
        </a>
        <a
          download={"forbit-secondary-" + kic + ".json"}
          href={"/api/secondary?kic=" + kic}
        >
          Download evidence ↓
        </a>
      </div>
    </article>
  );
}

function Panel({ data }) {
  const [filter, setFilter] = useState(""),
    [chosen, setChosen] = useState(""),
    [limit, setLimit] = useState(6);
  const { archive = {}, replay = {} } = data.counts || {};
  const rows = data.leads.filter((r) =>
    [r.k, r.gaia, ...r.signals.map((x) => names[x.channel])]
      .join(" ")
      .toLowerCase()
      .includes(
        filter
          .trim()
          .toLowerCase()
          .replace(/^kic\s*/, ""),
      ),
  );
  const errors =
    (archive.errors || 0) + (replay.errors || 0) + (replay.timing_errors || 0);
  const gaps = (replay.gaps || 0) + (replay.expired || 0);
  const skipped = (archive.unverified || 0) + (replay.unverified || 0);
  const flagged = (channel) =>
    data.leads.filter((row) =>
      row.signals.some((item) => item.channel.startsWith(channel)),
    ).length;
  return (
    <>
      <p>
        {Date.now() - Date.parse(data.stamp) > 600000
          ? "Last report is stale"
          : data.state}{" "}
        {data.stamp && "· " + stamp(data.stamp) + " UTC"}
      </p>
      <p>
        These methods can suggest stars to inspect. They cannot change the main
        search, send alerts or contact anyone. An upgrade needs a new blind test
        and human approval.
      </p>
      <div className="colourStats">
        <div>
          <b>{fmt(archive.reviewed)}</b>Earlier records checked
        </div>
        <div>
          <b>{fmt(replay.compared)}</b>Pulse comparisons
        </div>
        <div>
          <b>{fmt(data.leads.length)}</b>Distinct stars flagged
        </div>
      </div>
      <p>
        We look for light pulses that repeat in later Kepler observations. We
        also retry rejected dips with a wider timing range. Each star appears
        once in the list, even when several methods flag it.
      </p>
      <div className="activityRows">
        <div>
          <span>Alternate periods</span>
          <b>{count(flagged("alternate"), "star")}</b>
        </div>
        <div>
          <span>Box pulses</span>
          <b>{count(flagged("box"), "star")}</b>
        </div>
        <div>
          <span>Expanded pulse search</span>
          <b>{count(flagged("expanded"), "star")}</b>
        </div>
        <div>
          <span>Wider timing</span>
          <b>
            {count(flagged("timing-"), "star")} from{" "}
            {count(replay.timing_fits, "fit")}
          </b>
        </div>
      </div>
      <p>
        {count(replay.coverage_skipped, "curve")} lacked pulse coverage ·{" "}
        {count(errors, "processing error")} · {count(gaps, "cache gap")} ·{" "}
        {count(skipped, "unverified input")}
      </p>
      <div className="colourLookup">
        <input
          type="search"
          aria-label="Filter secondary leads"
          placeholder="KIC, Gaia or method"
          value={filter}
          onChange={(e) => {
            setFilter(e.target.value);
            setChosen("");
            setLimit(6);
          }}
        />
      </div>
      <div className="colourChoices">
        {rows.slice(0, limit).map((r) => (
          <React.Fragment key={r.k}>
            <button
              aria-expanded={chosen === r.k}
              onClick={() => setChosen(chosen === r.k ? "" : r.k)}
            >
              <span>
                KIC {r.k}
                {r.signals.map((x) => (
                  <small key={x.channel + x.digest}>
                    {names[x.channel]} · {x.period.toFixed(4)} days
                  </small>
                ))}
                {r.matches.length > 0 && (
                  <small>Possible catalogue match</small>
                )}
              </span>
              <b>{chosen === r.k ? "Close" : "Inspect"}</b>
            </button>
            {chosen === r.k && <Detail kic={r.k} />}
          </React.Fragment>
        ))}
      </div>
      {!rows.length && (
        <p>{filter ? "No matching leads." : "No eligible leads yet."}</p>
      )}
      {rows.length > limit && (
        <button className="sample" onClick={() => setLimit((n) => n + 10)}>
          Show more · {fmt(rows.length - limit)} remaining
        </button>
      )}
    </>
  );
}

export default function Secondary() {
  const [data, setData] = useState(null),
    [message, setMessage] = useState("");
  async function refresh() {
    setData(null);
    setMessage("Loading…");
    try {
      setData(await get("/api/secondary"));
      setMessage("");
    } catch {
      setMessage("The private review list is unavailable.");
    }
  }
  return (
    <details
      className="colourBrowser"
      onToggle={(e) => {
        if (e.target === e.currentTarget && e.target.open) refresh();
      }}
    >
      <summary>Secondary discovery channels</summary>
      <button className="sample" style={{ float: "right" }} onClick={refresh}>
        Refresh
      </button>
      {message && <p role="status">{message}</p>}
      {data && <Panel data={data} />}
    </details>
  );
}
