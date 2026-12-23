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
import Sweep from "./Sweep";
import ScienceProgress from "./ScienceProgress";
import Research from "./Research";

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
  queued: "Awaiting companion checks",
  screened: "Catalogue screened",
  reference: "Reference",
  review: "Internal review",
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

function Benchmark({ results }) {
  return (
    <details className="panel lab-benchmark">
      <summary>
        Kepler recovery benchmark ·{" "}
        {results ? "Compare two searches" : "Running"}
      </summary>
      <p>
        Each search selects a period on two early quarters and checks it on two
        later quarters. The samples share stars. A pass means the signal
        survived this part of the search.
      </p>
      {results && (
        <table>
          <thead>
            <tr>
              <th>Challenge</th>
              <th>CPU reference</th>
              <th>Station screen</th>
            </tr>
          </thead>
          <tbody>
            {Object.entries({
              CONFIRMED: "Known planets recovered",
              PLANET: "Injected planets recovered",
              "FALSE POSITIVE": "Known false positives passed",
              BINARY: "Injected binaries passed",
              BLOCK: "Noise controls passed",
            }).map(([k, label]) => (
              <tr key={k}>
                <th>{label}</th>
                {["baseline", "gpu"].map((key) => {
                  const v = results[key][k];
                  return (
                    <td key={key}>
                      {v.hits} / {v.n}
                      <small>
                        {v.interval95.map((x) => Math.round(100 * x)).join("–")}
                        %
                      </small>
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      )}
      <p>
        Ranges show 95% Wilson intervals. The searches use different period
        ranges and rejection rules. This small, selected sample cannot measure
        survey reliability.
      </p>
      <a className="accent" href="/api/benchmark" download>
        Download open benchmark · code, public data manifest and{" "}
        {results ? "results" : "instructions"} ↓
      </a>
    </details>
  );
}

function ModelFits({ job }) {
  const r = job.result;
  const depth = r.timing?.depth;
  return (
    <section className="lab-pre">
      <b>Planet and binary fits</b>
      <p>
        Models fit early quarters. Positive margins favor a planet on later
        data. Values near zero provide little separation.
      </p>
      {depth && r.hosts.some((h) => "stress" in h) && (
        <p>
          Early dip · {depth.depth.toFixed(0)} ± {depth.error.toFixed(0)} ppm
          across {depth.n} events
        </p>
      )}
      {r.hosts.map((h) => (
        <div className="lab-model" key={h.host.source}>
          <b>
            {h.host.source} · {h.host.radius.toFixed(3)} solar radii
          </b>
          <p>
            Circular margin {h.late_margin} · {h.solutions.planet.radius_earth}{" "}
            Earth radii for a circular planet
          </p>
          {h.stress ? (
            <>
              <p>
                Including eccentric orbits · <b>{h.stress.margin}</b> against
                the strongest later binary fit. Lowest margin after omitting one
                quarter · {h.stress.minimum ?? "unavailable"}.
              </p>
              <details>
                <summary>Which orbits competed?</summary>
                <p>
                  Early data select the planet model. Each competing binary gets
                  a chance to challenge it on the later data. A margin of 25 is
                  required under every stellar assumption.
                </p>
                <table>
                  <thead>
                    <tr>
                      <th>Orbit</th>
                      <th>Days</th>
                      <th>Late gain</th>
                    </tr>
                  </thead>
                  <tbody>
                    {[h.stress.planet, h.stress.rival].map((v) => (
                      <tr key={v.kind}>
                        <th>
                          {v.kind === "planet"
                            ? "Planet"
                            : v.kind === "binary"
                              ? "Binary"
                              : "Binary at 2P"}
                          <br />
                          <small>
                            {v.eccentricity
                              ? `e = ${v.eccentricity}, ω = ${v.omega_deg}°`
                              : "Circular"}
                          </small>
                        </th>
                        <td>{v.period.toFixed(4)}</td>
                        <td>{v.late_gain}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
                <p>
                  Gain measures the reduction in weighted squared error compared
                  with a flat light curve.
                </p>
                {h.stress.planet.bound && (
                  <p className="lab-warn">
                    The planet fit reached a parameter limit. The inferred
                    geometry is uncertain.
                  </p>
                )}
                {h.stress.rival.bound && (
                  <p className="lab-warn">
                    The binary fit reached a parameter limit. It can challenge
                    the planet interpretation, but its physical parameters
                    remain uncertain.
                  </p>
                )}
              </details>
            </>
          ) : (
            h.stress === null && <p>Eccentric comparison inconclusive.</p>
          )}
          <details>
            <summary>Shape recovery on these timestamps</summary>
            {Object.entries(h.injection).map(([k, v]) => (
              <p key={k}>
                {
                  {
                    planet: "Planet",
                    binary: "Binary",
                    double_period_binary: "Twice-period binary",
                  }[k]
                }{" "}
                · {v.resolved} of {v.trials} simulated signals met both
                flat-bottom checks.
              </p>
            ))}
            <p>
              These trials reuse residuals. They test what the cadence and noise
              could hide.
            </p>
          </details>
        </div>
      ))}
      <p>{r.assumptions}</p>
    </section>
  );
}

function Cutout({ band, image }) {
  const { pixels, x, y, centroid_x, centroid_y } = image;
  const fitted = Number.isFinite(centroid_x) && Number.isFinite(centroid_y);
  const levels = pixels.flat().sort((a, b) => a - b);
  const n = pixels.length;
  const sky = levels[Math.floor(levels.length / 2)];
  const scale = Math.max(1e-12, levels.at(-1) - sky);
  const color = (v) => {
    const t = Math.asinh((8 * Math.max(0, v - sky)) / scale) / Math.asinh(8);
    return `rgb(${8 + 240 * t * t} ${22 + 225 * t} ${35 + 216 * Math.sqrt(t)})`;
  };
  return (
    <figure>
      <svg
        viewBox={`0 0 ${n} ${n}`}
        role="img"
        aria-label={
          band + " unWISE cutout with catalogue position" +
          (fitted ? " and fitted center" : ", no reliable fit")
        }
      >
        <g shapeRendering="crispEdges">
          {pixels.map((row, j) =>
            row.map((v, i) => (
              <rect
                key={j * n + i}
                x={i}
                y={n - 1 - j}
                width={1}
                height={1}
                fill={color(v)}
              />
            )),
          )}
        </g>
        <circle
          cx={x + 0.5}
          cy={n - y - 0.5}
          r={2.3}
          stroke="#77ffe1"
          strokeWidth={0.11}
          fill="none"
        />
        {fitted && (
          <path
            transform={`translate(${centroid_x + 0.5} ${n - centroid_y - 0.5})`}
            d="M-1 0H1 M0 -1V1"
            stroke="#ffc16b"
            strokeWidth={0.18}
          />
        )}
      </svg>
      <figcaption>
        {band} · {band === "W1" ? "3.4" : "12"} µm
        {!fitted && " · No reliable center"}
      </figcaption>
    </figure>
  );
}

function Imaging({ job }) {
  const { bands, sed, assumptions, registration } = job.result;
  const angle = (value) => Number.isFinite(value) ? value.toFixed(2) + "″" : "Unavailable";
  return (
    <section className="lab-pre">
      <b>unWISE image check</b>
      {bands.W1.stamp && bands.W3.stamp && (
        <>
          <div className="lab-cutouts">
            {["W1", "W3"].map((band) => (
              <Cutout key={band} band={band} image={bands[band].stamp} />
            ))}
          </div>
          <small>
            Ring at catalogue position · Cross when a center is fitted · 2.75″ per
            pixel. Each image has its own brightness scale.
            <br />
            <a href="https://unwise.me/" target="_blank" rel="noreferrer">
              unWISE
            </a>{" "}
            / NASA/JPL-Caltech / D. Lang (Perimeter Institute)
          </small>
        </>
      )}
      <div className="lab-fit">
        <div>
          <small>W3 flux</small>
          <strong>{bands.W3.flux_mjy.toFixed(2)}</strong>
          <span>± {bands.W3.sigma_mjy.toFixed(2)} mJy</span>
        </div>
        <div>
          <small>W3 offset</small>
          <strong>{angle(bands.W3.offset_arcsec)}</strong>
          <span>Image centroid {bands.W3.centroid_status}</span>
        </div>
        <div>
          <small>W4 signal</small>
          <strong>{bands.W4.sky_snr}</strong>
          <span>Sky noise units</span>
        </div>
      </div>
      {registration && (
        <div className="lab-model">
          <p>
            W1 to W3 separation · {angle(registration[0].relative_arcsec)} on the
            displayed tile. Review above 1.5″.
          </p>
          <details>
            <summary>
              Fixed-position fit · {registration.length}{" "}
              {registration.length === 1 ? "tile" : "overlapping tiles"}
            </summary>
            {registration.map((tile) => (
              <p key={tile.file}>
                {tile.file.split("-")[1]} · separation {angle(tile.relative_arcsec)} ·
                aperture {tile.aperture_mjy.toFixed(3)} mJy
                {tile.profile ? (
                  <>
                    {" "}
                    · profile {tile.profile.flux_mjy.toFixed(3)} ±{" "}
                    {tile.profile.sigma_mjy.toFixed(3)} mJy from{" "}
                    {tile.profile.sky_count} sky controls. Minimum exposure
                    count {tile.profile.min_exposures}.
                    {tile.profile_margin_sigma != null && (
                      <>
                        {" "}
                        Excess margin {tile.profile_margin_sigma} nominal
                        errors.
                      </>
                    )}
                  </>
                ) : (
                  " · insufficient profile coverage"
                )}
              </p>
            ))}
          </details>
        </div>
      )}
      {sed && (
        <details>
          <summary>Stellar spectrum · {sed.temperature_k} K fit</summary>
          <p>
            W3 margin above the upper stellar fit · {sed.w3_margin_sigma}{" "}
            nominal errors.
            {sed.robust_margin_sigma != null && (
              <>
                {" "}
                The lowest margin when testing the fit with all five bands and
                dropping one at a time is {sed.robust_margin_sigma}.
              </>
            )}
          </p>
          <table>
            <thead>
              <tr>
                <th>Band</th>
                <th>Measured</th>
                <th>Stellar fit</th>
              </tr>
            </thead>
            <tbody>
              {["J", "H", "Ks", "W1", "W2", "W3", "W4"].map((b, i) => (
                <tr key={b}>
                  <th>{b}</th>
                  <td>{sed.flux_mjy[i].toFixed(3)}</td>
                  <td>{sed.photosphere_mjy[i].toFixed(3)}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <small>Flux density in mJy · 2MASS and unWISE</small>
        </details>
      )}
      <p>{assumptions}</p>
    </section>
  );
}

function Prefilter({ evidence, digest }) {
  const f = evidence.prefilter;
  const url = "/api/figure?id=" + digest;
  const source = f.records.Gaia?.value;
  const history = f.history?.tests.find((x) => x.method === "target");
  const published = evidence.catalogues?.filter(
    (r) => r.same && r.source === "report",
  );
  const complete = Object.values(f.records).filter(
    (r) => r.value != null && r.expires * 1000 > Date.now(),
  ).length;
  const worst = f.offsets.length
    ? Math.max(...f.offsets.map((q) => q.offset))
    : null;
  return (
    <section className="lab-pre">
      <div className="lab-line">
        <b>Kepler prefilter</b>
        <span className="lab-warn">
          {complete < 4 ? "Checks pending" : f.status}
        </span>
      </div>
      <div className="lab-fit">
        <div>
          <small>Max offset</small>
          <strong>{worst == null ? "—" : worst + "″"}</strong>
          <span>{f.offsets.length} quarters</span>
        </div>
        <div>
          <small>Gaia RUWE</small>
          <strong>{source?.ruwe.toFixed(3) ?? "—"}</strong>
          <span>Limit 1.4</span>
        </div>
        <div>
          <small>Odd / even</small>
          <strong>
            {f.shape.odd_even_z == null
              ? "—"
              : f.shape.odd_even_z.toFixed(2) + "σ"}
          </strong>
          <span>Limit 3σ</span>
        </div>
      </div>
      {published?.map((r) => (
        <p key={r.url} className="lab-warn">
          Public report for this target ·{" "}
          <a className="link" href={r.url} target="_blank" rel="noreferrer">
            {r.label} ↗
          </a>
        </p>
      ))}
      {f.holds.length > 0 && (
        <ul>
          {f.holds.map((x) => (
            <li key={x}>{x}</li>
          ))}
        </ul>
      )}
      <a
        href={url}
        target="_blank"
        rel="noreferrer"
        title="Open full-resolution figure"
      >
        <img
          src={url}
          width="1280"
          height="808"
          alt="Early and late folded Kepler measurements and difference images by quarter"
        />
      </a>
      <div className="lab-line">
        <a href={url} download={"KIC-" + f.target.kic + "-review.png"}>
          Download figure ↓
        </a>
        <span>{complete} of 4 archive checks current</span>
      </div>
      {history && (
        <p>
          Historical TESS target S/N {history.snr ?? "—"} across {history.n}{" "}
          events.{" "}
          {f.history.unresolved
            ? "Some neighboring sources are unresolved. "
            : ""}
          A future repeat is a separate check.
        </p>
      )}
      {evidence.adjustment?.resolution_limited && (
        <p>
          Search calibration is limited by {evidence.adjustment.null_n}{" "}
          comparable controls in the smallest group. The search cannot resolve
          the required false-alarm threshold.
        </p>
      )}
      {evidence.replication && (
        <p>
          Independent evidence ·{" "}
          {evidence.replication.private_route ||
            evidence.replication.tess ||
            "Awaiting observations"}
          . Discovery submission disabled.
        </p>
      )}
      <details>
        <summary>Shape and catalogue evidence</summary>
        <p>
          {f.shape.phase_locked && "Both windows use fixed timing. "}Flat
          fraction is the estimated fraction of total duration spent at the
          bottom of a trapezoid. Uncertainty comes from omitting one quarter at
          a time. A grazing planet can also have a V-shaped dip.
        </p>
        {["early", "late"].map((w) => {
          const v = f.shape[w];
          return (
            <p key={w}>
              {w === "early" ? "Early" : "Late"} ·{" "}
              {v
                ? `${(v.flat * 100).toFixed(1)} ± ${(v.flat_error * 100).toFixed(1)}% flat · ${v.resolved ? "resolved" : "uncertain"}`
                : "shape unavailable"}
            </p>
          );
        })}
        <p>
          {source?.target_epoch && (
            <>
              Motion corrected to {source.target_epoch} · {source.raw_offset}″ →{" "}
              {source.offset}″<br />
            </>
          )}
          {f.target.gaia} · TIC {f.target.tic.join(", ") || "unresolved"}
          <br />
          KBONUS · {f.target.ra.toFixed(7)}°, {f.target.dec.toFixed(7)}°
          {source?.j2000 && (
            <>
              <br />
              J2000 · {source.j2000.ra.toFixed(7)}°,{" "}
              {source.j2000.dec.toFixed(7)}°
            </>
          )}
        </p>
        {f.simbad && (
          <p>
            SIMBAD · {f.simbad.reason}
            {f.simbad.offset_arcsec != null && (
              <>
                {" "}
                · {f.simbad.main_id} ({f.simbad.otype || "untyped"}) ·{" "}
                {f.simbad.offset_arcsec}″
              </>
            )}
          </p>
        )}
        {["Gaia", "ExoFOP", "SIMBAD", "VSX"].map((name) => {
          const record = f.records[name],
            v = record?.value;
          return (
            <p key={name}>
              {name} ·{" "}
              {v == null
                ? "pending or unavailable"
                : name === "Gaia"
                  ? "DR3 identity matched"
                  : v.length +
                    " " +
                    {
                      ExoFOP: "community TIC matches",
                      SIMBAD: "objects within 10″",
                      VSX: "variables within 60″",
                    }[name]}{" "}
              {record?.source && (
                <a
                  className="link"
                  target="_blank"
                  rel="noreferrer"
                  href={record.source.url}
                >
                  Source ↗
                </a>
              )}
            </p>
          );
        })}
      </details>
      <p>
        Manually check identities, nearby sources and prior publications before
        considering specialist review.
      </p>
      <div className="lab-search">
        {Object.entries(f.searches).map(([label, url]) => (
          <a key={label} href={url} target="_blank" rel="noreferrer">
            {label} ↗
          </a>
        ))}
      </div>
    </section>
  );
}

function TripleCheck({ digest }) {
  const url = "/api/triple?id=" + encodeURIComponent(digest);
  const [result, setResult] = useState(null);
  useEffect(() => {
    const ctrl = new AbortController();
    get(url, ctrl.signal).then(setResult).catch(() => {
      if (!ctrl.signal.aborted) setResult({ failed: true });
    });
    return () => ctrl.abort();
  }, [url]);
  if (!result) return null;
  if (result.failed) return <p>Triple catalogue check unavailable. Prior work remains unchecked.</p>;
  const { catalogue: c, timing } = result;
  if (!c) return null;
  const counts = ["primary", "secondary"].map(kind => timing?.windows
    .filter(w => w.kind === kind && w.aperture === 1.5)
    .reduce((sum, w) => sum + w.events.length, 0));
  return (
    <section className="lab-model">
      <b>Previously reported triple candidate · TIC {c.tic}</b>
      <p><a href={"https://doi.org/" + c.doi} className="link" target="_blank" rel="noreferrer">
        A. W. Doos · 10 Dec 2026, with erratum</a> lists this Gaia source at {c.inner} d and {c.outer} d.
        {" "}{c.etv ? "Check the published eclipse timings." : "The catalogue gives no eclipse-timing verdict for this row."}
        {" "}No discovery priority claimed.</p>
      {timing && <>
        <p>{timing.status} We timed {counts[0]} primary and {counts[1]} secondary eclipses in
          sectors {[...new Set(timing.windows.map(w => w.sector))].join(", ")}.
          The giant’s estimated radius is {timing.radius_solar.toFixed(1)} R☉.
          A separate inner pair could orbit at {timing.models.map(m => m.inner_axis_solar.toFixed(1)).join(" or ")} R☉.</p>
        <details>
          <summary>Can Gaia predict the eclipse times?</summary>
          <p>Leave one TESS sector out at a time. Fit a constant period and compare with the predicted
            light travel delay from the Gaia spectroscopic orbit. The table shows prediction error in seconds
            (RMS). Lower is better.</p>
          {timing.models.map(m => <React.Fragment key={m.mode}>
            <p>{m.mode} mass assumption · giant {m.giant.toFixed(2)} M☉ · pair {m.pair.toFixed(2)} M☉</p>
            <table><thead><tr><th>Eclipse</th><th>Radius (px)</th><th>Linear</th><th>+ delay</th></tr></thead>
              <tbody>{m.tests.map(t => <tr key={t.kind+t.aperture}>
                <th>{t.kind}</th><td>{t.aperture}</td>
                <td>{Math.round(t.linear.held_out_rms)}</td><td>{Math.round(t.predicted.held_out_rms)}</td>
              </tr>)}</tbody>
            </table>
          </React.Fragment>)}
          <p>The two apertures share pixels. Four observing windows provide limited leverage on the outer orbit.
            Dynamical perturbations and orbit errors remain unmodeled.</p>
          <a className="link" href={url} download="triple-timing.json">Download eclipse times and model residuals ↓</a>
        </details>
      </>}
    </section>
  );
}

function CompanionField({ report }) {
  const { field, velocity, tess } = report;
  const xp = field.xp[0];
  const nearest = [...field.neighbors].sort((a,b) => a.arcsec - b.arcsec)[0];
  const tested = tess.sectors.filter(s => !s.training && s.events >= 3);
  return (
    <>
      <h3>Orbit and field checks</h3>
      <div className="lab-fit">
        <div><small>Velocity scale</small><strong>{velocity.amplitude}×</strong><span>Relative to prediction</span></div>
        <div><small>Reduced χ²</small><strong>{velocity.reduced_chi}</strong><span>Nominal errors</span></div>
        <div><small>TESS repeats</small><strong>{tess.repeated} / {tested.length}</strong><span>Later sectors</span></div>
      </div>
      <p>Removing one velocity at a time gives a scale of {velocity.range.join(" – ")}.
        The largest residual is {velocity.max_residual}σ. Atmosphere, instrument and orbital
        uncertainties can affect this test.</p>
      <details>
        <summary>Stellar assumptions and published Gaia solutions</summary>
        <p>Primary mass {Number(field.mass.m1).toFixed(2)} M☉ · {field.mass.combination_method}.
          {" "}Gaia table flags {field.mass.flag || "none"}.{" "}
          <a className="link" href="https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html" target="_blank" rel="noreferrer">ESA definitions</a></p>
        {xp?.mass_gspphot && <p>The Gaia photometric model gives a primary of {Number(xp.mass_gspphot).toFixed(2)} M☉.
          {" "}That would imply {xp.alternative_mass?.toFixed(2)} M☉ for a dark secondary at the fitted orbit.</p>}
        {xp?.short_axis_solar && <p>Stellar radius {Number(xp.radius_gspphot).toFixed(2)} R☉ · separation for
          the same pair at the eclipse period {xp.short_axis_solar} R☉.</p>}
        {field.solutions.concat(field.lia).map((s,i) => (
          <p key={i}>{s.solution_type || "RVS line integral"} · {Number(s.period).toFixed(2)} days
            {s.semi_amplitude_primary && " · " + Number(s.semi_amplitude_primary).toFixed(2) + " km/s"}</p>
        ))}
        <p>These products share Gaia observations. They cannot supply independent confirmation.</p>
      </details>
      <details>
        <summary>TESS photometry · {tess.sectors.length} of {tess.available} sectors</summary>
        {tess.prediction && <p>Frozen {tess.prediction[0].toFixed(6)} d period from {tess.prior_period ? "Gaia eclipses" : "the first usable TESS sector"}.
          The first sector fixes phase and duration. Each later sector tests both apertures.</p>}
        {tess.sectors.map(s => (
          <p key={s.sector}><b>S{s.sector}</b> · {s.bins ? (
            <>{s.training ? "Training" : s.repeat ? "Repeated dip" : "Inconclusive"} · {s.events} events
              {s.depth_ppm && " · " + s.depth_ppm.join(" / ") + " ppm"}
              {s.offset_px != null && " · difference offset " + s.offset_px + " px"}
              {s.half_phase?.depth_ppm && <><br/>Half a cycle later · {s.half_phase.depth_ppm.join(" / ")} ppm</>}
              <br/>Free search {s.free_days} d · {s.bins} time bins</>
          ) : "Insufficient clean measurements"}</p>
        ))}
        <p>{field.neighbors.length} Gaia neighbours within 60″ up to five magnitudes fainter.
          {nearest && " Nearest at " + nearest.arcsec + "″."}
          {field.neighbors.filter(n=>n.delta_g<0).map(n=>(
            <span key={n.source_id}> A source {Math.abs(n.delta_g)} mag brighter lies {n.arcsec}″ away.</span>
          ))} These are field measurements.
          A small offset cannot rule out an unresolved blend.</p>
      </details>
    </>
  );
}

function CompanionChecks({ evidence }) {
  const { deep, assessment } = evidence;
  const { register, refits, velocity, light, spectra, gaia } = deep;
  return (
    <section className="lab-model">
      <b>Companion follow-up</b>
      <p>
        <a className="link" href="https://arxiv.org/abs/2612.04279" target="_blank" rel="noreferrer">
          Gaia DR4 black-hole register
        </a>{" · "}
        {register ? (
          <>
            {register.gaia_black_hole_name && register.gaia_black_hole_name + " · "}
            {register.gaia_black_hole_candidate_id} · level {register.confidence_level} · {register.period?.toFixed(3)} d
            {register.refute_reason && " · refuted (" + register.refute_reason + ")"}
          </>
        ) : "No exact ID in this table. Publication history remains open."}
      </p>
      <div className="lab-fit">
        <div><small>Fitted mass</small><strong>{assessment.fit_mass_solar?.toFixed(2)} M☉</strong>
          <span>Dark companion assumed</span></div>
        <div><small>Stress test</small><strong>{assessment.stressed_solar.toFixed(2)} M☉</strong>
          <span>Conservative inputs</span></div>
        <div><small>Stable refits</small><strong>{refits ? refits.filter(f => f.stable).length + " / " + refits.length : "—"}</strong>
          <span>One block omitted</span></div>
      </div>
      {!deep.extended ? (
        <p>Detailed review starts at {deep.threshold} M☉ in the stress test.</p>
      ) : (
        <>
          <p><b>{evidence.field_check ? "Passed initial velocity screen" : velocity.status}</b> · {velocity.valid} of {velocity.total} usable Gaia radial velocities.
            {velocity.double_lines && " Possible double lines."}
            {" "}Gaia spectroscopy shares the mission with the astrometry.</p>
          {velocity.orbit_chi2 != null && (
            <p>Predicted velocity span {velocity.predicted_span_kms} km/s · observed {velocity.observed_span_kms} km/s.
              {" "}Fixed orbit χ² {velocity.orbit_chi2} · constant velocity χ² {velocity.constant_chi2}.
              {" "}These are diagnostic fits with nominal errors.</p>
          )}
          <details>
            <summary>Ground spectroscopy · 4″ search radius</summary>
            {Object.entries(spectra).map(([name, rows]) => (
              <div key={name}>
                <p>{name} · {rows.length} nearby records</p>
                {rows.map((r,i) => (
                  <p key={i}>{r.APOGEE || r.ObsID} · {r.separation_arcsec}″ ·{" "}
                    {r.HRV ? r.HRV + " km/s" : "No velocity"}{r.Nvis && " · " + r.Nvis + " visits"}</p>
                ))}
              </div>
            ))}
            <p>Each match needs a separate identity and timing check.</p>
          </details>
          <details>
            <summary>Orbit stability and luminous alternatives</summary>
            {refits.map((f,i) => (
              <p key={i}>Block {i+1} · {f.removed} visits removed · {f.days ? f.days + " d" : "Unresolved"} ·{" "}
                {f.stable ? "Stable" : f.reason || "Review required"}{f.flags?.length ? " · " + f.flags.join(", ") : ""}</p>
            ))}
            <p>Scaled photocentre motion {light.measured}. The largest value in a simple main-sequence model is{" "}
              {light.single} for one luminous companion and {light.equal_pair} for an equal pair.
              {" "}Evolved stars and other triples remain possible.</p>
          </details>
        </>
      )}
      {evidence.field_check && <CompanionField report={evidence.field_check} />}
      {gaia?.eclipse_days && (
        <p className="lab-warn">
          Gaia DR4 models eclipses every {gaia.eclipse_days} d. Check the light curve for a
          binary, a third star or contamination before interpreting the orbital mass.
        </p>
      )}
      {evidence.prior?.simbad?.length > 0 && (
        <details>
          <summary>SIMBAD within {evidence.prior.radius_arcsec}″ · {evidence.prior.simbad.length} matches</summary>
          {evidence.prior.simbad.map((row) => (
            <p key={row.main_id}>{row.main_id} · {row.otype} · {row.nbref} references</p>
          ))}
          <p>Nearby entries need an identity check.</p>
        </details>
      )}
    </section>
  );
}

function Evidence({ item, map, checks }) {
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
            {e.epochs && <>{e.epochs.provider} · {e.epochs.transits && <>{e.epochs.transits} transits · </>}</>}
            {fit.grid.toLocaleString("en-US")} trial frequencies ·{" "}
            {fmt(fit.span_days)} days observed. The comparison depends on the
            assumed errors and the periods searched.
          </p>
        </>
      )}
      {report.program === "Companions" && <TripleCheck key={item.digest} digest={item.digest} />}
      {e.deep && <CompanionChecks evidence={e} />}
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
      {e.models && <ModelFits job={e.models} />}
      {e.imaging && <Imaging job={e.imaging} />}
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
          {e.cutout.training_detector && "Camera " + e.cutout.training_detector[0] + " · CCD " + e.cutout.training_detector[1] + " · "}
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
      {e.prefilter && <Prefilter evidence={e} digest={item.digest} />}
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
      <h3>Suggested review route</h3>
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
        {review.holds
          .filter((reason) => !e.prefilter?.holds.includes(reason))
          .map((reason) => (
            <li key={reason}>{reason}</li>
          ))}
      </ul>
      {checks && (
        <details className="lab-operator">
          <summary>Required before contact</summary>
          <ol>
            {checks.map((text) => (
              <li key={text}>{text}</li>
            ))}
          </ol>
          <p>
            Record the independent reviewer, strongest objection, decisive
            measurement and verified reproduction archive. Each check needs a
            source and a written finding. Only the station operator can stage a
            private draft and approve it for one specialist. Nothing is sent
            here.
          </p>
        </details>
      )}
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
  const follow = data.feeds.find((f) => f.lane === "Forensics");
  const field = data.feeds.find((f) => f.lane === "FieldChecks");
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
      <ScienceProgress data={data.progress} now={data.stamp} />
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
      {data.expert && (
        <div className="lab-review-line">
          <span>Specialist review</span>
          <b>{data.expert.internal} internal reviews across all searches</b>
          <span>{data.expert.approved} approvals logged</span>
          <span>{data.expert.contacted} contacts recorded</span>
        </div>
      )}
      <Research data={data.research} reports={data.reports} now={data.stamp}
        select={(name,target) => {
          setLane(name);
          setSelected(target);
          document.querySelector(".lab-tabs")?.scrollIntoView({ block: "start" });
        }}
      />
      <Sweep
        report={data.sweep}
        available={data.reports.TESS}
        map={map}
        select={(target) => {
          setLane("TESS");
          setSelected(target);
          document.querySelector(".lab-tabs")?.scrollIntoView({ block: "start" });
        }}
      />
      <Benchmark results={data.benchmark} />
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
      {lane === "Companions" && follow && (
        <p className={follow.failure || follow.problem ? "lab-warn" : ""}>
          Companion follow-up · {fmt(follow.pending)} queued · {fmt(follow.retry)} retries.
          {" "}All passing orbits enter the Gaia register check. Higher mass estimates trigger velocity and stability tests.
          {follow.failure || follow.problem ? " " + (follow.failure || follow.problem) : ""}
          {field && <> Field checks · {fmt(field.pending)} queued · {fmt(field.retry)} retries.
            {" "}{field.failure || field.problem}</>}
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
              {v.screen && (
                <small className="lab-screen">
                  {v.screen}
                  {v.cautions > 0
                    ? " · " +
                      v.cautions +
                      (v.cautions === 1 ? " caution" : " cautions")
                    : ""}
                </small>
              )}
            </button>
          ))}
          {!rows.length && <p>Awaiting completed checks.</p>}
        </div>
        {item ? (
          <Evidence
            key={item.digest}
            item={item}
            map={map}
            checks={data.expert?.checks[lane]}
          />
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
                    {v.failure && <small> · {v.failure}</small>}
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
