import React from "react";
import { fmt, stamp } from "./shared";
import "./progress.css";

function Count({ title, value, total }) {
  return (
    <div>
      <span>{title}</span>
      <strong>
        {fmt(value)} <small>/ {fmt(total)}</small>
      </strong>
      <div className="sci-track">
        <div style={{ width: total ? (100 * value) / total + "%" : 0 }} />
      </div>
    </div>
  );
}

function Checks({ data }) {
  const { models: m, reviews: r, timing: t, resolution: s } = data;
  const block = s.block_rank;
  return (
    <details>
      <summary>What’s holding up a result?</summary>
      <p>
        <b>Model delivery.</b> {m.fitted} fits saved, {m.visible} attached to
        current reviews, {m.stale} stale. Eligible targets need usable Gaia
        data.{" "}
        {r.missing
          ? r.missing + " reviews could not be linked to current runs."
          : ""}
      </p>
      <p>
        <b>Current catalogue checks.</b>{" "}
        {Object.entries(r.catalogues || {})
          .map(([key, n]) => key + " " + n + "/" + r.hosts)
          .join(" · ")}
        . {r.shortlist} of {r.hosts} clear the initial checks. A missing check
        keeps the star on hold.
      </p>
      {r.shortlist_hosts?.map((star) => (
        <p key={star.kic}>
          <a href={"#stars/" + star.kic}>KIC {star.kic}</a>
          {" · "}
          {star.blockers.length
            ? star.blockers.join(". ")
            : "Check independent support before review."}
        </p>
      ))}
      <p>
        <b>Position.</b> {r.position_pct ?? "—"} per 100 reviews have offsets
        under 2″ across at least two quarters. {r.position_matched} also match a
        screened period.{" "}
        {r.screen_hours != null && (
          <>
            That’s {r.position_per_hour} per hour across{" "}
            {r.screen_hours.toFixed(2)} recorded hours of GPU screening.
          </>
        )}{" "}
        This measures follow-up yield. Nearby stars can still explain a dip.
      </p>
      <p>
        <b>Search statistics.</b> {fmt(s.stars)} stars screened, {fmt(s.scored)}{" "}
        scored, {fmt(s.resolution_limited)} limited by the number of noise
        controls.{" "}
        {s.last_rank_min != null && (
          <>
            The best pool has {fmt(s.best_null_n)} controls. Even the least
            stringent scored rank needs {fmt(s.last_rank_min)}.
          </>
        )}{" "}
        {r.adjusted} reviews pass the multiple-search correction.
      </p>
      <p>
        <b>Future observations.</b> {t.eligible} of {fmt(t.hosts)} latest
        forecasts have events to check.{" "}
        {t.eligible
          ? t.repeat +
            " repeated and " +
            t.sensitive_miss +
            " had a sensitive miss."
          : "No repeat rate yet."}{" "}
        {block.zero_exceedance_capacity} of {s.zero_exceedance} reviewed signals
        with no stronger noise peak could fit enough observation times in the
        forecast window. The proposed test still needs independent visits with
        sufficient coverage.
      </p>
      {!!block.opportunities?.length && (
        <ul>
          {block.opportunities.map((x) => (
            <li key={x.kic}>
              <a href={"#stars/" + x.kic}>KIC {x.kic}</a> · {x.available}{" "}
              possible times, at least {x.minimum} independent visits needed
            </li>
          ))}
        </ul>
      )}
      <p>
        <b>Independent support.</b> {r.supported_per_100 ?? "—"} per 100 reviews
        clear all checks for private follow-up. Contact remains manual.
      </p>
    </details>
  );
}

const labels = {
  PLANET: "Planted transit",
  BINARY: "Simulated binary",
  BLOCK: "Resampled noise",
  CONFIRMED: "Confirmed planet",
  EB: "Known eclipsing binary",
  "FALSE POSITIVE": "Known false positive",
  COMPARISON: "Comparison star",
};
function CoverageTrial({ trial }) {
  if (!trial) return null;
  const { groups, pairs } = trial;
  const planet = groups.planet;
  const cohorts = [
    ["planet", "Planet hosts"],
    ["binary", "Eclipsing binaries"],
    ["distant", "Distant stars"],
    ["noise", "Simulated noise"],
    ["paired", "Binary in a pair"],
    ["near", "Nearby star"],
  ];
  return (
    <details className="coverage-trial">
      <summary>TESS trial · Latest visit or best coverage?</summary>
      <p>
        We picked a visit using only timestamps and quality flags, then opened
        the brightness data. On {planet.hosts} known planet hosts, the latest
        visit had enough measurements on {planet.latest_measured} stars. The
        coverage choice had enough on {planet.chosen_measured}. All{" "}
        {planet.trigger_gains} extra triggers came from stars without enough
        data on the latest visit.
      </p>
      <table aria-label="TESS timing triggers by observing strategy">
        <thead>
          <tr>
            <th>Triggers / targets</th>
            <th>Latest</th>
            <th>Chosen</th>
            <th>Repeat wins</th>
          </tr>
        </thead>
        <tbody>
          {cohorts.map(([key, label]) => {
            const row = groups[key];
            const paired = key === "near" || key === "paired";
            return (
              <tr key={key}>
                <th scope="row">{label}</th>
                <td>{paired ? "—" : row.latest_trigger + " / " + row.hosts}</td>
                <td>
                  {row.chosen_trigger} / {row.hosts}
                </td>
                <td>
                  {row.chosen_persistent} / {row.hosts}
                </td>
              </tr>
            );
          })}
        </tbody>
      </table>
      <p>
        A trigger means the predicted dip beat every comparison time. Repeat
        wins also require it to win in more than half the cycles of that visit.
        Missing measurements stay in the totals. An eclipse or a chance
        alignment can also trigger this test.
      </p>
      <p>
        Each binary and its neighbour share one visit. Both stars triggered in{" "}
        {pairs.both_triggered} of {groups.near.hosts} fields. The light could
        come from the same source. Both passed the repeat check in{" "}
        {pairs.both_persistent} fields. Distant stars use an unrelated clock.
        Only the simulated noise is guaranteed to contain no transits.
      </p>
      <p>
        <a
          href="https://github.com/odcpw/forbit/tree/main/research/coverage24"
          rel="noreferrer"
          target="_blank"
        >
          Read the protocol and results ↗
        </a>
      </p>
    </details>
  );
}

function Controls({ controls: c, trials }) {
  const tess = trials.reserve23,
    motion = trials.link23;
  return (
    <details>
      <summary>Recovery and false matches</summary>
      {tess ? (
        <p>
          <b>TESS return visits.</b> {tess.recovered} of {tess.hosts} known
          planets recovered. {tess.status["insufficient common coverage"]}{" "}
          lacked comparable coverage, {tess.status["early: no early clock"]} had
          no forecast and {tess.scored - tess.recovered} missed. On the separate
          timing check, the median absolute error was{" "}
          {tess.median_minutes.toFixed(2)} minutes across {tess.timed} hosts.
          These known planets cannot establish a false-alarm rate.
        </p>
      ) : (
        <p>TESS trial unavailable.</p>
      )}
      {motion ? (
        <p>
          <b>Asteroid associations.</b> On {motion.selected} known paths the
          gravity model chose {motion.totals.gravity.correct} correct matches
          and abstained {motion.totals.gravity.silent} times. With the real
          object removed, the number of wrong links was{" "}
          {motion.totals.gravity.absent_wrong} (
          {motion.per_thousand.absent_wrong} per 1,000 trials). These were
          constructed fields.
        </p>
      ) : (
        <p>Asteroid trial unavailable.</p>
      )}
      {c ? (
        <>
          <p>
            <b>Kepler benchmark · {c.stamp.slice(0, 10)}.</b> Excluded{" "}
            {c.overlap} previously screened stars from {c.completed} completed
            controls. A hit means the detector triggered. The first three rows
            reuse the same {c.completed - c.overlap} stars. Rates describe this
            sample only. The ranges are approximate 95% Wilson intervals
            assuming independent stars.
          </p>
          <table>
            <thead>
              <tr>
                <th>Control</th>
                <th>Hits / stars</th>
                <th>Per 1,000</th>
              </tr>
            </thead>
            <tbody>
              {Object.entries(labels).map(([key, title]) => {
                const v = c.rates[key];
                if (!v) return null;
                return (
                  <tr key={key}>
                    <th scope="row">{title}</th>
                    <td>
                      {v.hits} / {v.n}
                    </td>
                    <td>
                      {v.n > 1 ? (
                        <>
                          {v.per_thousand}
                          {v.wilson_per_thousand && (
                            <small>{v.wilson_per_thousand.join("–")}</small>
                          )}
                        </>
                      ) : (
                        "—"
                      )}
                    </td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </>
      ) : (
        <p>Benchmark unavailable. Counts could not be verified.</p>
      )}
    </details>
  );
}

function Groups({ related: g }) {
  if (g.state === "incomplete") return <p>Shared timing check unavailable.</p>;
  return (
    <details className="sci-groups">
      <summary>
        Shared timing · {g.linked} stars in {g.groups.length} groups
      </summary>
      <p>
        {g.direct_pairs} pairs have matching clocks. A chain can connect stars
        that do not match each other. Shared pixels and repeated events can make
        one signal appear many times. Select a star to inspect it.
      </p>
      {g.groups.map((group) => (
        <details key={group.members.join("-")}>
          <summary>
            KIC {group.members[0]} + {group.members.length - 1} ·{" "}
            {group.direct_pairs} direct, {group.indirect_pairs} indirect
          </summary>
          <p>
            {group.same_stamp_pairs} pairs share an image cutout.{" "}
            {group.reused_host_windows} of {group.distinct_host_windows}{" "}
            distinct event windows appear in multiple comparisons.
          </p>
          <div className="sci-scroll">
            <table>
              <thead>
                <tr>
                  <th>Kepler pair</th>
                  <th>Period ratio</th>
                  <th>Distance</th>
                  <th>Events</th>
                  <th>Quarters</th>
                  <th>Depth ρ</th>
                  <th>Shifted ρ</th>
                  <th>Raw ρ</th>
                </tr>
              </thead>
              <tbody>
                {group.edges.map((e) => (
                  <tr key={e.a + "-" + e.b}>
                    <th scope="row">
                      <a href={"#stars/" + e.a}>{e.a}</a> ·{" "}
                      <a href={"#stars/" + e.b}>{e.b}</a>
                    </th>
                    <td>{e.ratio}</td>
                    <td>{e.arcsec}″</td>
                    <td>{e.windows}</td>
                    <td>{e.quarters}</td>
                    <td>{e.rho ?? "—"}</td>
                    <td>{e.shift_rho ?? "—"}</td>
                    <td>{e.sap_rho ?? "—"}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p>
            ρ measures how closely event depths vary together within a quarter.
            Compare with shifted events and raw aperture measurements. A dash
            means insufficient evidence.
          </p>
          <ul>
            {group.checks.map((x) => (
              <li key={x}>{x}</li>
            ))}
          </ul>
        </details>
      ))}
    </details>
  );
}

export default function ScienceProgress({ data, now }) {
  if (!data) return <p>Review counts unavailable.</p>;
  const { models: m, reviews: r } = data;
  const age = Date.parse(now) - Date.parse(data.stamp);
  return (
    <section className="panel sci" aria-label="Kepler review progress">
      <div className="lab-line">
        <h2>Kepler review</h2>
        <span>{stamp(data.stamp)} UTC</span>
      </div>
      {!(age >= 0 && age < 1200000) && (
        <p role="alert">Counts may be out of date.</p>
      )}
      {(!m.current || !m.benchmark || !!m.stale || m.stalled) && (
        <p role="alert">Model delivery needs attention.</p>
      )}
      <div className="sci-counts">
        <Count
          title="Eligible fits delivered"
          value={m.visible}
          total={m.eligible}
        />
        <Count
          title="Four catalogues current"
          value={r.external}
          total={r.hosts}
        />
        <Count title="Within 2″ of target" value={r.position} total={r.hosts} />
        <Count
          title="Independent support"
          value={r.independent}
          total={r.hosts}
        />
      </div>
      <Checks data={data} />
      <CoverageTrial trial={data.trials.coverage24} />
      <Controls controls={data.controls} trials={data.trials} />
      <Groups related={data.related} />
    </section>
  );
}
