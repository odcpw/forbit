import React from "react";
import { fmt, stamp } from "./shared";

function Recheck({ report, link }) {
  const r = report.result;
  const rv = r.kind === "velocity";
  return (
    <div>
      {link(rv ? "Companions" : "Infrared", report.target)}
      {rv ? (
        <>
          <b>
            {r.visits} velocities · {r.folds.length} time blocks
          </b>
          <span>
            Leaving out one block at a time, the orbit beat both simpler models
            in{" "}
            {
              r.folds.filter((v) => v.orbit < v.constant && v.orbit < v.trend)
                .length
            }{" "}
            of {r.folds.length} blocks.
          </span>
          <small>
            Summed prediction χ² · orbit {r.score.orbit}, constant{" "}
            {r.score.constant}, trend {r.score.trend}. Lower is better. Mass
            flag {r.flag || "absent"}.
          </small>
        </>
      ) : (
        <>
          <b>{r.relative.toFixed(2)}″ between W1 and W3</b>
          <span>
            Across {r.models.length} assumed widths, allowing a displaced source
            improved the fit on{" "}
            {r.models.filter((m) => m.loss_ratio < 1).length} pixel-split
            checks.
          </span>
          <small>
            W3 is {r.counterpart.w3.toFixed(2)}″ from the Gaia position. The
            fixed profile gives {Math.round(100 * r.ratio)}% of the aperture
            flux.
          </small>
        </>
      )}
      <small>{r.limit}</small>
      <small title={report.digest}>
        {report.current ? "On hold" : "Earlier evidence"} ·{" "}
        {report.digest.slice(0, 12)}
      </small>
    </div>
  );
}

function Catalog({ catalog: c, link }) {
  if (!c) return null;
  return (
    <details className="lab-model">
      <summary>
        Catalogue timing · {c.targets.length} of {c.reviewed} review targets
      </summary>
      <p>
        Within 1°, we compared the predicted dip times with eclipsing binaries
        {c.sources.koi
          ? " and NASA Kepler Objects of Interest"
          : " only. NASA timing data unavailable"}
        . Moving each target through {c.shifts} evenly spaced phases gives{" "}
        {c.phase_expectation} matches on average at these periods. This check
        cannot identify the source or assign a false alarm probability.
      </p>
      <div className="sweep-list">
        {c.targets.map(({ target, neighbors, seasons }) => (
          <div key={target.id}>
            {link("Kepler", "KIC " + target.kic)}
            <span>
              {target.period.toFixed(5)} d · {neighbors.length} catalogue{" "}
              {neighbors.length === 1 ? "entry" : "entries"}
            </span>
            <details>
              <summary>Timing and seasonal depth</summary>
              {neighbors.map((v) => (
                <p key={v.label + v.kic + v.period}>
                  KIC {v.kic} · {v.label}
                  <br />
                  {v.period.toFixed(5)} d · {v.arcsec}″ away · {v.ratio} · up to{" "}
                  {v.minutes} min apart
                </p>
              ))}
              {seasons.length > 0 && (
                <small>
                  Median of quarter averages, grouped by spacecraft orientation
                </small>
              )}
              {seasons.map((v) => (
                <p key={v.quarters.join("-")}>
                  Q{v.quarters.join(", ")} · {fmt(v.ppm)} ppm
                </p>
              ))}
            </details>
          </div>
        ))}
      </div>
    </details>
  );
}

function Trial({ trial: t, late }) {
  const groups = {
    deep: "Deep",
    long: "Long period",
    outside2: "Outside DR25 · tier 2",
    red: "Red",
  };
  return (
    <div>
      <b>Blind noise test · {late ? "Update delayed" : t.state}</b>
      <span>
        {t.enrolled} of {t.goal} hosts enrolled · {t.completed} processed
      </span>
      {t.state !== "Complete" ? (
        <small>
          {t.enrolled < t.goal
            ? "Scoring starts after enrollment closes. "
            : ""}
          Results stay hidden until the last host.
        </small>
      ) : (
        <>
          <span>
            {t.eligible ? "Eligible for review" : "Validation gate not met"} ·{" "}
            {t.usable} usable · {t.skipped} skipped
          </span>
          {t.interval && (
            <small>
              Change in Brier loss {t.delta.toPrecision(3)} · 95% interval{" "}
              {t.interval.map((v) => v.toPrecision(3)).join(" to ")}. Negative
              favors the new forecast.
            </small>
          )}
          <details>
            <summary>Group coverage and forecasts</summary>
            <p>
              Each row compares the old and new estimates with the observed rate
              of extreme peaks.
            </p>
            {Object.entries(groups).map(([id, label]) => {
              const cells = t.cells.filter((cell) => cell.group === id);
              const count = cells[0]?.hosts ?? 0;
              const pct = (v) => (100 * v).toFixed(2) + "%";
              return (
                <div key={id}>
                  <p>
                    <b>{label}</b> · {count} usable{" "}
                    {count < 40 ? " · below minimum" : ""}
                  </p>
                  {cells.map((c) => (
                    <p key={c.family + c.period[0]}>
                      <small>
                        {c.family} · {c.period.join("–")} d · {c.exceeders}{" "}
                        hosts above threshold
                        <br />
                        Old {pct(c.old)} · New {pct(c.predicted)} · Observed{" "}
                        {pct(c.observed)}
                      </small>
                    </p>
                  ))}
                </div>
              );
            })}
          </details>
        </>
      )}
      <small>
        First-stage peaks only. Require at least 40 hosts in each of four
        groups, enough extreme cases, improved loss and calibrated estimates.
      </small>
      <small title={t.seal}>
        Protocol {t.seal.slice(0, 12)} · {stamp(t.stamp)} UTC
      </small>
    </div>
  );
}

function Repeat({ signal: s, checks, error }) {
  const match = checks?.find(
    (v) => v.input === s.input && v.period === s.period,
  );
  return (
    <details>
      <summary>
        KIC {s.kic} · {s.period.toFixed(5)} d · unverified
      </summary>
      <p>
        {s.early.n} early and {s.later.n} later windows · later signal-to-noise{" "}
        {s.later.snr}
      </p>
      {match ? (
        <>
          <small>
            Each step subtracts one more cycle fitted to early data. A nearly
            whole number of cycles per repeat can mimic a pulse.
          </small>
          {match.modes.map((m, i) => (
            <p key={i}>
              {m.days.toFixed(5)} d · {m.cycles.toFixed(3)} cycles
              <br />
              Later signal-to-noise {m.later.snr ?? "unavailable"}
            </p>
          ))}
          <small>These checks reuse the same observations.</small>
        </>
      ) : (
        <small>
          {error
            ? "Timing check failed. Retrying next cycle."
            : "Waiting for the next timing check"}
        </small>
      )}
    </details>
  );
}

const populations = {
  deep: "Deep",
  long: "Long",
  outside2: "Faint",
  red: "Faint red",
};

function Study({ report: t, pulse, late }) {
  if (!t) return null;
  const closed = t.state === "Complete";
  const stale = !closed && t.state !== "Incomplete" && late(t.stamp, 180);
  return (
    <div>
      <b>
        {pulse ? "Pulse recovery" : "Noise forecasts"} ·{" "}
        {closed
          ? t.passed
            ? "Passed for review"
            : "Held"
          : stale
            ? "Update delayed"
            : t.state}
      </b>
      <span>
        {t.completed} of {t.goal} stars processed
      </span>
      <small>
        Usable ·{" "}
        {Object.entries(populations)
          .map(([key, label]) => label + " " + (t.groups[key] ?? 0))
          .join(" · ")}
      </small>
      <small>
        {pulse
          ? "One injected pulse train per star. Recovery requires the right period and phase across the observations."
          : "Four pilot draws predict the next twelve. Each group gets equal weight at the historical 99th percentile."}
      </small>
      {closed && pulse && (
        <>
          <span>
            Recovered {t.candidate} vs {t.baseline} previously · {t.wins} gains
            · {t.losses} losses
          </span>
          <small>
            Paired one-sided p = {t.paired_p.toPrecision(3)} · {t.extra_hosts}{" "}
            stars with new control flags
          </small>
          <details>
            <summary>Recovery and control flags</summary>
            {t.strata.map((s) => (
              <p key={s.group}>
                {populations[s.group]} · {s.candidate} vs {s.baseline} of {s.n}{" "}
                usable
              </p>
            ))}
            {Object.entries(t.controls).map(([name, c]) => (
              <p key={name}>
                {name} · {c.candidate} vs {c.baseline} flagged
              </p>
            ))}
            <small>
              Untouched data may contain real signals. Flags measure review
              volume.
            </small>
          </details>
        </>
      )}
      {closed && !pulse && (
        <>
          {t.balanced_interval && (
            <span>
              Change in Brier loss {t.balanced_delta.toPrecision(3)} · 95%
              interval{" "}
              {t.balanced_interval.map((v) => v.toPrecision(3)).join(" to ")}.
              Lower is better.
            </span>
          )}
          <details>
            <summary>Forecast checks by group</summary>
            <p>
              Each group needs 40 usable stars. Each check needs five stars
              above threshold, no increase in loss and a bias interval
              containing zero.
            </p>
            {t.cells.map((c) => (
              <p key={[c.group, c.family, c.period[0]].join("-")}>
                {populations[c.group]} · {c.family} · {c.period.join("–")} d ·{" "}
                {c.exceeders} of {c.hosts} above threshold
                <br />
                <small>
                  Loss change {c.delta.toPrecision(3)} · bias interval{" "}
                  {c.bias_interval.map((v) => v.toPrecision(3)).join(" to ")}
                </small>
              </p>
            ))}
          </details>
        </>
      )}
      <small title={t.seal}>
        Protocol {t.seal.slice(0, 12)} · {stamp(t.stamp)} UTC
      </small>
    </div>
  );
}

export default function Research({ data, reports, now, select }) {
  if (!data) return null;
  const { pairs, bright, trial, rechecks, noise, pulses } = data;
  const delayed = (t, sec) => Date.parse(now) - Date.parse(t) > sec * 1000;
  const link = (lane, name) =>
    reports[lane]?.some((item) => item.target === name) ? (
      <button type="button" className="link" onClick={() => select(lane, name)}>
        {name}
      </button>
    ) : (
      <strong>{name}</strong>
    );
  return (
    <details className="panel lab-benchmark research">
      <summary>
        Research checks
        {bright && ` · ${fmt(bright.searched)} stars checked for brightenings`}
        {pairs &&
          ` · ${pairs.review.length} targets share timing with another search result`}
        {pairs?.catalog &&
          ` · ${pairs.catalog.targets.length} match catalogue timing`}
      </summary>
      <p>
        These searches run separately. They cannot change rankings or contact
        anyone.
      </p>
      {(noise || pulses) && (
        <>
          <h3>Balanced blind validation</h3>
          <p>
            The two tests use different stars. Deep and long survey targets have
            DR25 coverage. Both faint groups lie outside DR25, one drawn from
            the red-star catalogue. Results stay hidden until each test closes.
            Neither test measures the odds of a discovery.
          </p>
          <div className="sweep-list">
            <Study report={noise} late={delayed} />
            <Study report={pulses} pulse late={delayed} />
          </div>
          {noise?.state === "Complete" && pulses?.state === "Complete" && (
            <details className="lab-model">
              <summary>Replay the statistics offline</summary>
              <p>
                <a className="link" href="/api/study" download>
                  Download study measurements
                </a>{" "}
                · JSON without raw light curves
              </p>
              <p>
                Run from the matching fOrbit checkout with the science
                dependencies installed. No GPU or network connection is needed.
              </p>
              <p>
                <code>
                  python station/study_replay.py forbit-study.json --noise{" "}
                  {noise.results} --pulses {pulses.results}
                </code>
              </p>
            </details>
          )}
        </>
      )}
      <div className="sweep-list">
        {bright && (
          <div>
            <b>
              Recurring brightenings ·{" "}
              {delayed(bright.stamp, 120) ? "Update delayed" : bright.state}
            </b>
            <span>
              {fmt(bright.searched)} stars searched ·{" "}
              {fmt(bright.counts.repeat || 0)} with repeated signals
            </span>
            <small>
              Periods from 0.7 to 300 days. The later observations and aperture
              flux must support the brightening.
            </small>
            <small>
              {fmt(bright.counts.coverage || 0)} with limited coverage ·{" "}
              {fmt(bright.counts.invalid || 0)} invalid · {stamp(bright.stamp)}{" "}
              UTC
            </small>
            {bright.signals.map((s) => (
              <Repeat
                key={s.kic + "-" + s.period}
                signal={s}
                checks={pairs?.pulses}
                error={pairs?.pulse_error}
              />
            ))}
          </div>
        )}
        {trial && (
          <Trial
            trial={trial}
            late={trial.state !== "Complete" && delayed(trial.stamp, 180)}
          />
        )}
      </div>
      {rechecks && (
        <>
          <h3>Candidate rechecks</h3>
          <div className="sweep-list">
            {Object.values(rechecks.reports).map((report) => (
              <Recheck key={report.digest} report={report} link={link} />
            ))}
          </div>
        </>
      )}
      {pairs && (
        <>
          <h3>Shared Kepler timing</h3>
          <Catalog catalog={pairs.catalog} link={link} />
          <p>
            {fmt(pairs.hosts)} stars compared within 1° · {pairs.matches.length}{" "}
            pairs involve review targets · {stamp(pairs.stamp)} UTC
            {delayed(pairs.stamp, 1800) ? " · Update delayed" : ""}
          </p>
          <p>
            Periods and predicted event times must agree across the mission.
            Shared dips can point to contamination or a detector effect. The
            match alone cannot tell us which star is responsible.
          </p>
          <div className="sweep-list">
            {pairs.matches.map(({ a, b, arcsec, ratio, minutes, measured }) => (
              <div key={a.id + a.kind + b.id + b.kind}>
                <span>
                  {link("Kepler", "KIC " + a.kic)} ·{" "}
                  {link("Kepler", "KIC " + b.kic)}
                </span>
                <span>
                  {a.period.toFixed(5)} d and {b.period.toFixed(5)} d · {ratio}
                </span>
                <small>
                  {arcsec}″ apart · predicted times differ by up to {minutes}{" "}
                  min
                </small>
                {measured ? (
                  <small>
                    {measured.windows} shared windows · {measured.both_dimmer}{" "}
                    dimmed together
                    {measured.rho != null &&
                      " · depth correlation ρ = " + measured.rho}
                  </small>
                ) : (
                  <small>Timing comparison only</small>
                )}
              </div>
            ))}
          </div>
        </>
      )}
    </details>
  );
}
