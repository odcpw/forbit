import React, { useEffect, useRef, useState } from "react";
import { createRoot } from "react-dom/client";
import "./style.css";
import Flight from "./Flight";
import Ledger from "./Ledger";
import { fmt, stamp, Stamp } from "./shared";
import { X } from "lucide-react";
import "./showcase.css";

function Observation({ o }) {
  const [frame, choose] = useState(0);
  const [window, change] = useState("late");
  const [sample, point] = useState(24);
  const y = o[window];
  return (
    <section>
      <h3>
        {o.name} · {o.source}
      </h3>
      {o.source === "Kepler" ? (
        <>
          <p>
            Kepler measured a dip in starlight every {o.period.toFixed(5)} days
            as this known planet passed in front of its star. We fitted the
            orbit to early measurements and used it to predict {o.holdout.n}{" "}
            later transits.
          </p>
          <div className="switches">
            {["early", "late"].map((k) => (
              <button
                key={k}
                aria-pressed={window === k}
                onClick={() => change(k)}
              >
                {k === "early" ? "Early fit" : "Later observations"}
              </button>
            ))}
          </div>
          <svg
            className="curve"
            viewBox="0 0 500 157"
            role="img"
            aria-label="Relative brightness in parts per million, folded around transit"
            onPointerMove={(e) => {
              const r = e.currentTarget.getBoundingClientRect();
              point(
                Math.max(
                  0,
                  Math.min(
                    47,
                    Math.round(
                      (((e.clientX - r.left) * 500) / r.width - 15) / 10,
                    ),
                  ),
                ),
              );
            }}
          >
            {[0, 5000, 10000, 15000].map((n) => (
              <path
                key={n}
                stroke="#2c4055"
                d={"M0 " + (13 + n * 0.008) + "h500"}
              />
            ))}
            <polyline
              stroke="#72e7e0"
              fill="none"
              strokeWidth="2.4"
              points={y
                .map((n, i) => [15 + 10 * i, 13 - n * 0.008].join(","))
                .join(" ")}
            />
            <path
              d={"M" + (15 + sample * 10) + " 0v150"}
              stroke="#ffbd62"
              strokeDasharray="3 4"
            />
            <circle
              cx={15 + sample * 10}
              cy={13 - y[sample] * 0.008}
              r={5}
              fill="#ffc171"
            />
          </svg>
          <input
            className="bins"
            type="range"
            min={0}
            max={47}
            value={sample}
            aria-label="Transit sample"
            onChange={(e) => point(Number(e.target.value))}
          />
          <p>
            {(((sample - 23.5) * o.hours * 60) / 12).toFixed(0)} min from center
            · {fmt(y[sample])} ppm relative brightness
          </p>
          <p>
            Later depth {fmt(o.holdout.depth)} ppm · raw aperture median{" "}
            {fmt(o.raw_aperture_median_ppm)} ppm. The odd and even dips differ
            by {o.odd_even_z.toFixed(2)} standard errors. Secondary eclipse
            signal-to-noise {o.secondary.toFixed(2)}.
          </p>
        </>
      ) : (
        <>
          <p>
            Four ZTF exposures on 5 March 2021 show asteroid 85008. Each cutout
            follows the object. Step through the exposures to see how its
            position changes.
          </p>
          <div className="frames">
            <Stamp pixels={o.frames[frame].pixels} />
            <div>
              <div className="switches">
                {o.frames.map((_, i) => (
                  <button
                    key={i}
                    aria-label={"Exposure " + (i + 1)}
                    aria-pressed={frame === i}
                    onClick={() => choose(i)}
                  >
                    {i + 1}
                  </button>
                ))}
              </div>
              <p>
                RA {o.frames[frame].ra.toFixed(5)}°<br />
                Dec {o.frames[frame].dec.toFixed(5)}°
              </p>
            </div>
          </div>
          <p>
            Motion {Math.hypot(o.east, o.north).toFixed(2)} arcsec per hour ·
            JPL position within {o.match.toFixed(3)} arcsec.
          </p>
        </>
      )}
      <details>
        <summary>Raw observations and checksums</summary>
        {o.inputs.map((f, i) => (
          <div key={i}>
            <a href={f.url} target="_blank" rel="noreferrer">
              {o.source} FITS {i + 1} ↗
            </a>
            <code>{f.digest}</code>
          </div>
        ))}
        Report SHA-256<code>{o.digest}</code>
      </details>
    </section>
  );
}
function Guide({ data }) {
  return (
    <>
      <p>
        fOrbit searches public telescope archives for changes in light and
        motion. Drag to pan, scroll or pinch to zoom, and choose a target to fly
        to its coordinates. On a keyboard use the arrows, + and −. Home returns
        to the Kepler field.
      </p>
      <h3>Reading the sky</h3>
      <p>
        Amber marks your selection. The map plots angular positions. It samples
        recent Kepler screens, K2 archive replays, TESS image strips and alerts
        from ZTF and Rubin. Two reference observations show objects astronomers
        already know. No marker represents a discovery claim.
      </p>
      <p>
        {fmt(data.stats.stars)} stars screened · {fmt(data.stats.fields)} field
        visits · {fmt(data.stats.tracks)} tracks linked. Open Research for
        coverage and blind tests. Counts refresh about once a minute.
      </p>
      <h3>Data and imagery</h3>
      <p>
        Photometry from <a href="https://archive.stsci.edu/">MAST</a>, images
        from <a href="https://irsa.ipac.caltech.edu/">IRSA</a> and alerts via{" "}
        <a href="https://lasair-lsst.readthedocs.io/en/develop/core_functions/alert-streams.html">
          Lasair
        </a>
        . Sky by Ernie Wright, NASA Scientific Visualization Studio ·{" "}
        <a href="https://svs.gsfc.nasa.gov/3895/">Deep Star Maps</a> and{" "}
        <a href="https://svs.gsfc.nasa.gov/4851/">Milky Way</a>. Colors enhanced
        for orientation. <a href="/stars-license.txt">Star catalogue credit</a>.
      </p>
    </>
  );
}
const json = async (path) => {
  const r = await fetch(path, {
    cache: "no-store",
    signal: AbortSignal.timeout(9500),
  });
  if (!r.ok) throw Error();
  return r.json();
};
function App() {
  const dialog = useRef();
  const [panel, set] = useState("Guide"),
    [snapshot, accept] = useState(),
    [refs, save] = useState([]),
    [now, tick] = useState(Date.now()),
    [offline, flag] = useState(false);
  useEffect(() => {
    let loaded = false;
    async function refresh() {
      try {
        const x = await json("/snapshot.json");
        if (!x.flight?.points) throw Error();
        accept((last) => (last?.utc >= x.utc ? last : x));
        flag(false);
      } catch {
        flag(true);
        try {
          const backup = await json("/initial.json");
          accept((last) => last || backup);
        } catch {}
      }
      if (!loaded)
        try {
          save(await json("/references.json"));
          loaded = true;
        } catch {}
    }
    refresh();
    let timer = setInterval(refresh, 45000),
      clock = setInterval(() => tick(Date.now()), 10000);
    return () => {
      clearInterval(timer);
      clearInterval(clock);
    };
  }, []);
  if (!snapshot)
    return (
      <div className="connecting">
        {offline
          ? "Sky data unavailable. Retrying shortly…"
          : "Opening the Kepler field…"}
      </div>
    );
  const stale = offline || Math.abs(now - Date.parse(snapshot.utc)) > 180000;
  const data = {
    ...snapshot,
    stale,
    flight: {
      ...snapshot.flight,
      points: [...refs, ...snapshot.flight.points],
    },
  };
  const show = (p) => {
    set(p);
    dialog.current.showModal();
    dialog.current.scrollTop = 0;
  };
  const target = typeof panel === "object" ? panel : null;
  return (
    <>
      <header className="flightHeader showcase">
        <a className="logo" href="/">
          <img src="/orbit.svg" alt="" />
          fOrbit
        </a>
        <nav>
          <a
            aria-current="page"
            href="#sky"
            onClick={() => window.scrollTo(0, 0)}
          >
            Observatory
          </a>
          {["Observations", "Research", "Guide"].map((n) => (
            <button key={n} onClick={() => show(n)}>
              {n}
            </button>
          ))}
        </nav>
        <div className="health">
          <i className={stale ? "dot amber" : "dot"} />
          <span>{stale ? "Last snapshot" : "Updated"}</span>
          <time dateTime={data.utc}>{stamp(data.utc).slice(5)} UTC</time>
        </div>
      </header>
      <Flight data={data} onInfo={() => show("Guide")} onRun={show} />
      <dialog
        ref={dialog}
        className="flightInfo visitor"
        aria-labelledby="modalTitle"
      >
        <div className="infoTop">
          <h2 id="modalTitle">{target ? target.name : panel}</h2>
          <button aria-label="Close" onClick={() => dialog.current.close()}>
            <X size={18} />
          </button>
        </div>
        {panel === "Guide" ? (
          <Guide data={data} />
        ) : panel === "Research" ? (
          <Ledger flight={data.flight} />
        ) : panel === "Observations" || target?.report ? (
          <>
            {!refs.length && (
              <p>Reference observations temporarily unavailable.</p>
            )}
            {refs
              .filter((o) => !target || target.report === o.source)
              .map((o) => (
                <Observation o={o} key={o.uid} />
              ))}
          </>
        ) : (
          target && (
            <>
              <h3>
                {target.source} · {target.status}
              </h3>
              <p>
                Right ascension {target.ra.toFixed(5)}° · Declination{" "}
                {target.dec.toFixed(5)}°
              </p>
              <p>
                {target.source === "TESS"
                  ? "Reference position for an image strip on a TESS detector. A single strip can include many stars."
                  : target.received
                    ? "A public alert records a change on the sky. The same object can appear in several packets."
                    : target.source === "K2"
                      ? "An archived K2 light curve reprocessed for variability."
                      : "A recent Kepler target screened for repeated changes in brightness."}
              </p>
              {[
                ["Observed", target.received && target.stamp],
                ["Processed", !target.received && target.stamp],
                ["Published", target.produced],
                ["Received", target.received],
              ].map(
                ([k, t]) =>
                  t && (
                    <p key={k}>
                      {k} · {stamp(t)} UTC
                    </p>
                  ),
              )}
              <a
                target="_blank"
                rel="noreferrer"
                href={
                  "https://aladin.cds.unistra.fr/AladinLite/?target=" +
                  encodeURIComponent(target.ra + " " + target.dec) +
                  "&fov=0.12"
                }
              >
                Open these coordinates in Aladin Lite ↗
              </a>
            </>
          )
        )}
      </dialog>
    </>
  );
}
createRoot(document.getElementById("root")).render(<App />);
