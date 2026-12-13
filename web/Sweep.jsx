import React from "react";
import { fmt, stamp } from "./shared";

export default function Sweep({ report, map, select, available }) {
  if (!report) return null;
  const { kepler, tess, enrollment, goals } = report;
  const motion = report.motion.counts;
  const short = Object.keys(goals).reduce(
    (s, k) => s + goals[k] - enrollment[k],
    0,
  );
  return (
    <details className="panel lab-benchmark sweep">
      <summary>
        Sky sweep · {fmt(kepler.total)} stars · {tess.rows.length} fourth-sector
        checks
      </summary>
      <p>
        Research snapshot · {stamp(report.stamp)} UTC. All search programs kept
        their usual queue order. These checks cannot promote a signal or start
        outreach.
      </p>
      <h3>Did the TESS dips return?</h3>
      <p>
        Of {tess.total} reviewed fields, {tess.rows.length} gave similar periods
        across three sectors. We fixed the predicted windows before checking a
        fourth sector. Dips count windows that got dimmer. A second dip halfway
        through the cycle can indicate a binary.
      </p>
      <div className="sweep-list">
        {tess.rows.map((r) => (
          <div key={r.target}>
            {available.some((item) => item.target === r.target) ? (
              <button className="link" onClick={() => select(r.target)}>
                {r.target} ↗
              </button>
            ) : (
              <strong>{r.target}</strong>
            )}
            <span>
              {r.period.toFixed(6)} d · sector {r.sector} · {r.state}
            </span>
            {r.n && (
              <span>
                {r.positive} / {r.n} dips · {fmt(r.ppm)} ppm · halfway{" "}
                {r.half == null ? "unmeasured" : fmt(r.half) + " ppm"} · peak{" "}
                {r.offset} px away
              </span>
            )}
            {r.orbits.map((v) => (
              <small key={v.gaia + v.period}>
                Nearby Gaia orbit · {v.period.toFixed(5)} d · {v.arcsec}″ from
                field center
              </small>
            ))}
          </div>
        ))}
      </div>
      <p>
        These are fields. More than one star can contribute to a pixel.
        Repetition alone cannot tell us which star changed or why.
      </p>
      <h3>Fading stars</h3>
      <p>
        Gaia flags {report.fading.eclipsing} of {report.fading.total}{" "}
        ground-based fading signals as likely eclipsing binaries. Its eclipsing
        binary table gives periods for{" "}
        {Object.keys(report.fading.periods).length} of them.
      </p>
      <h3>Moving objects</h3>
      <p>
        {fmt(motion.groups)} three-detection groups checked. Of{" "}
        {motion.extended || 0} groups with a later detection along their
        predicted path, {motion.all_extensions_matched || 0} had catalogue
        matches for every extension. A one-night track needs another night of
        observations.
      </p>
      <details className="lab-model">
        <summary>
          Kepler · {kepler.candidates.length} signals for inspection
        </summary>
        <p>
          Same 1.2–7 day search on all usable retained stars. We masked known
          transits and checked one period against later quarters. The list
          includes previously reviewed signals. Depths show the early and later
          measurements in parts per million. The strongest harmonic among
          multiples 2 through 10 is selected on early data. Its power is the
          fraction of brightness variance explained by a sinusoid at that
          frequency. Harmonics alone cannot establish the true period.
        </p>
        <div className="sweep-list">
          {kepler.candidates.map((r) => (
            <div key={r.screen}>
              <button
                className="link"
                onClick={() =>
                  map({
                    ...r,
                    id: "lab-" + r.screen,
                    source: "kepler",
                    status: "Research only",
                    review: 0,
                    pending: true,
                    fresh: true,
                    lab: true,
                  })
                }
              >
                {r.name} ↗
              </button>
              <span>
                {r.period.toFixed(6)} d · {fmt(Math.round(r.early))} →{" "}
                {fmt(Math.round(r.late))} ppm
              </span>
              <small>
                {r.seen
                  ? "Existing review or catalogue record"
                  : "Further checks required"}{" "}
                · eclipse check {r.eclipse.state}
              </small>
              {r.eclipse.subcycles && (
                <small>
                  {r.eclipse.subcycles.multiple}× frequency ·{" "}
                  {r.eclipse.subcycles.days.toFixed(6)} d · power{" "}
                  {(r.eclipse.subcycles.early * 100).toFixed(1)}% →{" "}
                  {(r.eclipse.subcycles.late * 100).toFixed(1)}%
                </small>
              )}
              {r.apertures.blockers.map((reason) => (
                <small key={reason}>{reason}</small>
              ))}
            </div>
          ))}
        </div>
      </details>
      <details className="lab-model">
        <summary>
          Blind validation ·{" "}
          {short ? short + " more hosts needed" : "reserved"}{" "}
        </summary>
        <p>
          Metadata only. No test light curves opened. {enrollment.planet} planet
          hosts, {enrollment.false_positive} false positives,{" "}
          {enrollment.binary} binaries and {enrollment.comparison} comparison
          stars reserved. The eclipse check has only been measured on
          development data.
        </p>
        <small>Prediction SHA-256 · {report.inputs.predictions}</small>
      </details>
    </details>
  );
}
