import React from "react";
import { ArrowUpRight, ChevronDown, Download } from "lucide-react";
import { fmt, stamp } from "./shared";
const labels = {
  outside: "Outside DR25",
  gap: "Short-duration gaps",
  outside2: "Tier 2 · Outside DR25",
  gap2: "Tier 2 · Short gaps",
  comparison: "Comparison stars",
  partial: "Incomplete search",
  complete: "All durations finished",
  unknown: "Unknown search",
  hidden: "Planet hosts",
  red: "Red dwarfs",
  long: "Long or irregular",
  ztf: "ZTF fields",
  deep: "General survey",
  planet: "Transit recovered",
  inverse: "Inverted flux",
  scramble: "Shifted quarters",
  block: "Resampled blocks",
  binary: "Eclipsing binary",
  blend: "Blended eclipse",
};
const ratio = (m) => (m?.n ? fmt(m.passed) + " / " + fmt(m.n) : "—");
const ci = (m, multiple = 100) =>
  m?.interval
    ?.map((v) =>
      (v * multiple).toLocaleString("en-US", { maximumFractionDigits: 1 }),
    )
    .join(" – ") || "—";
const color = {
  outside: "#65aafa",
  partial: "#b996ff",
  complete: "#60d9aa",
  unknown: "#8396a7",
};
function SearchControls({ run, audit, windows, Table }) {
  const rate = run.session_seconds > 0
    ? Math.round(run.session_controls * 3600 / run.session_seconds)
    : 0;
  const pct = (x) => x == null ? "—" : (100 * x).toFixed(2) + "%";
  return (
    <>
      <h3>CUDA period-search controls</h3>
      <p>
        {run.state} · {stamp(run.stamp)} UTC
      </p>
      <div className="controlMetrics">
        <div><strong>{fmt(run.controls)}</strong>Noise searches</div>
        <div><strong>{fmt(run.hosts)}</strong>Source stars</div>
        <div><strong>{fmt(run.refits)}</strong>CPU rechecks</div>
        <div><strong>{rate ? fmt(rate) : "—"}</strong>Searches/h this run</div>
      </div>
      <p>
        Each simulation searches 0.7–60 and 60–300 days. The CPU checks the
        strongest trials and a preselected sample. {fmt(run.random_hits)} of{" "}
        {fmt(run.random_audits)} random checks passed the signal cuts before
        catalogue review. {fmt(run.skipped)} skipped · {fmt(run.deferred)} deferred.
      </p>
      {windows && (
        <details>
          <summary>Coverage calibration · 60–300 days</summary>
          <p>How often did a noise peak exceed a roughly 1% threshold?
            Each comparison uses the same held-out stars. The matched threshold uses
            training stars with similar chances of recording three transits.</p>
          {!windows.rows.length && <p>Waiting for 200 training and 80 held-out stars in one population.</p>}
          {windows.rows.map(r => (
            <div key={[r.cohort,r.sparse,r.future].join("-")}>
              <b>{labels[r.cohort] || r.cohort} · {r.sparse ? "Lower" : "Higher"} coverage · {r.future ? "New arrivals" : "Initial sample"}</b>
              <p>{r.training} training stars · {r.held} held out · split at {pct(r.split)} of trial windows</p>
              {r.families.length ? (
                <div className="surveyResults"><Table headers={["Noise","Pooled","Matched","Target","95% interval"]}
                  rows={r.families.map(f=>[f.family,pct(f.pooled.observed),pct(f.matched.observed),
                    pct(f.matched.expected),f.matched.interval.map(pct).join(" – ")])}/></div>
              ) : <p>Waiting for at least 100 training and 40 held-out stars in this group.</p>}
            </div>
          ))}
          <p>The cutoff stays fixed for new arrivals. Intervals resample held-out stars.
            These are peak diagnostics before vetting. The live detector is unchanged.</p>
        </details>
      )}
      {audit && (
        <details>
          <summary>Noise follow-up · {audit.checks.filter(c => c.state === "Outside interval").length} outside interval</summary>
          <p>At {fmt(audit.hosts)} stars, {fmt(audit.random.survived)} of {fmt(audit.random.n)} preselected noise trials
            survived signal testing. Of {fmt(audit.selected.n)} separately selected extreme trials, {fmt(audit.selected.survived)} survived.
            {" "}The extreme trials cannot estimate the survey false-alarm rate.</p>
          {audit.checks.filter(c => c.state === "Outside interval").map(c => (
            <div key={[c.cohort,c.family,...c.period_days].join("-")}>
              <p><b>{labels[c.cohort] || c.cohort} · {c.family} · {c.period_days.join("–")} d</b><br/>
                {pct(c.observed)} of held-out trials exceeded the training cutoff, compared with {pct(c.prediction)} predicted.
                {" "}{c.contributing} of {c.held_out_hosts} stars produced {fmt(c.exceedances)} exceedances.
                {" "}Without the three largest contributors the observed fraction would be {pct(c.without_three)}.</p>
              <p>{c.top.map(t => "KIC " + t.kic + " (" + t.hits + "/" + t.draws + ")").join(" · ")}</p>
            </div>
          ))}
          <p>This sensitivity check keeps every star in the official results.
            {audit.unvalidated > 0 && " Unstable fits awaiting more data · " + audit.unvalidated}</p>
        </details>
      )}
      <details>
        <summary>Extreme-value model · {fmt(run.held)} held-out stars</summary>
        <p>
          For each cohort, noise model and period range, compare a generalized
          Pareto prediction with the fraction of held-out peaks above the training
          sample’s 99th percentile. Hosts stay together across trials.
        </p>
        {!run.model_checks.length ? (
          <p>Waiting for a cohort with 100 training stars and 40 held-out stars.</p>
        ) : (
          <div className="surveyResults">
            <Table headers={["Sample", "Predicted", "Held out"]}
              rows={run.model_checks.map((test) => [
                <>{labels[test.cohort] || test.cohort} · {test.family}
                  <small>{test.period_days.join("–")} d</small></>,
                pct(test.prediction),
                <>{pct(test.observed)}<small>{test.state}</small></>
              ])} />
          </div>
        )}
        <p>
          Intervals resample stars. These exploratory models cannot change
          discovery status, approval or specialist outreach.
        </p>
      </details>
    </>
  );
}

function PanelResults({ rates, Table }) {
  const cases = {
    CONFIRMED: "Confirmed",
    PLANET: "Injected planet",
    "FALSE POSITIVE": "False positive",
    EB: "Eclipsing binary",
    BINARY: "Injected binary",
    BLOCK: "Block noise",
    COMPARISON: "Comparison",
  };
  const cells = (kind, detector) => {
    const r = rates.find((item) => item.kind === kind && item.detector === detector);
    if (!r) return "—";
    return <>
      {fmt(r.hits)} / {fmt(r.n)}
      <small>{r.interval95.map((v) => Math.round(100*v)).join("–")}%</small>
    </>;
  };
  return <div className="surveyResults">
    <Table headers={["Case", "Station", "BLS"]}
      rows={Object.entries(cases).filter(([key]) => rates.some((row) => row.kind === key))
        .map(([key, title]) => [title, cells(key, "station_detector"), cells(key, "baseline")])} />
    <p>Counts show correct-period recoveries for planets and passes for other cases.
      Each range is a 95% Wilson interval. BLS is the reference box search.</p>
  </div>;
}

const recoveryGroups = {
  CONFIRMED: "Known planets", CONFIRMED_UNSEEN: "Previously unscreened planets",
  PLANET: "Injected planets", BINARY: "Injected binaries", BLOCK: "Noise",
  EB: "Eclipsing binaries", COMPARISON: "Comparison", "FALSE POSITIVE": "False positives",
};

function CandidateSearch({ report, Table }) {
  const { development, diagnostic, design } = report;
  const g = development.groups;
  const m = development.wrong;
  const gap = Object.entries(design.missing).filter(([, n]) => n > 0);
  return (
    <details>
      <summary>Multi-period search · research only · {development.hosts} stars</summary>
      <p><b>Live detector unchanged.</b>{" "}
        {gap.length ? "Fresh validation is blocked." : "Fresh validation is still required."}{" "}
        {gap.map(([key, missing]) => (
          <span key={key}>{recoveryGroups[key]} · {design.available[key]} eligible of {design.required[key]} needed ({missing} short).{" "}</span>
        ))}
        Population checked {stamp(report.stamp)} UTC.</p>
      <h4>Where we found the right period</h4>
      <p>Each list has up to six proposals. A match here means within 0.05% of the expected period.
        The new search concentrates on 1.2–7 days. The original GPU search covers a wider range.</p>
      <div className="surveyResults">
        <Table headers={["Development","Cases","GPU six","Trial six","Trial first"]}
          rows={["CONFIRMED","PLANET"].map(k => [recoveryGroups[k], g[k].n,
            g[k].proposal_original,g[k].proposal_ranked,g[k].proposal_first])}/>
      </div>
      <p>Of {m.unavailable} wrong-period misses with no close GPU or reference proposal, {m.rescued} returned
        to the top six. {m.new_pass} also cleared the full first-candidate checks.</p>
      <h4>What survived vetting</h4>
      <p>The original 50 ppm timing rule and 0.02% planet recovery tolerance apply to the first choice.
        Extra passes in negative groups count against the method.</p>
      <div className="surveyResults">
        <Table headers={["Group","Cases","Original","Trial","Added","Lost"]}
          rows={Object.keys(recoveryGroups).filter(k => g[k]).map(k => [
            recoveryGroups[k],g[k].n,g[k].original,g[k].trial,g[k].gained,g[k].lost])}/>
      </div>
      <details>
        <summary>Two injected planets · {diagnostic.hosts} fresh light curves</summary>
        <p>We added two simulated transits to each previously unscreened comparison star.
          Both CPU searches used the same period range and six slots. {diagnostic.excluded} hosts lacked coverage.</p>
        <div className="surveyResults">
          <Table headers={["Search","Inner","Outer","Both"]}
            rows={["reference","trial"].map(k => [
              k === "reference" ? "Box search" : "Multi-period",diagnostic.groups[k].first,
              diagnostic.groups[k].second,diagnostic.groups[k].both])}/>
        </div>
        <p>Both periods appeared on {diagnostic.paired.gain} additional hosts and disappeared on {diagnostic.paired.loss}.
          On unmodified data, {diagnostic.unmodified_passes} passed the trial screen.
          This exercise measures proposal recovery. Synthetic planets cannot qualify a method for deployment.</p>
      </details>
      <details>
        <summary>Correlated noise and displaced transits</summary>
        <p>A Gaussian process models time-correlated noise in each quarter. The ranking averages over
          stellar size, gravity, transit depth, duration and relative calibration. It removes the overlap
          with each selected signal before looking for the next one.</p>
        <p>We kept the later flux fixed and moved each predicted transit off its expected time in
          31 different patterns. On block-noise controls, {g.BLOCK.above_all} of {g.BLOCK.scored} unshifted templates
          beat all 31 alternatives. The same happened on {g.BINARY.above_all} of {g.BINARY.scored} injected binaries.
          A periodic signal alone cannot identify a planet. This check does not estimate survey false-alarm probability.</p>
      </details>
      <a href="/api/methods-kit" download>Download search code, paired results and injection records ↓</a>
    </details>
  );
}

function Holdout({ timing, Table }) {
  const { blind, ranking, download } = timing;
  if (!blind) return null;
  const misses = ranking?.wrong_period;
  return <>
    <details>
      <summary>One-use timing test · {blind.hosts} scored · {blind.passed ? "gate passed" : "change held"}</summary>
      <p>All {blind.reserved} reserved hosts accounted for. {blind.reserved - blind.hosts} excluded for coverage.
        {" "}{blind.prior} had ordinary survey screens before the experiment.
        The unscreened subset is part of the confirmed group.</p>
      <div className="surveyResults">
        <Table headers={["Group","Cases","50 ppm","200 ppm","Added","Lost","Paired p"]}
          rows={Object.entries(blind.pairs).map(([kind,v]) => [
            recoveryGroups[kind],v.n,v.original,v.wider,v.gained,v.lost,v.p?.toPrecision(3) ?? "—"
          ])}/>
      </div>
      <p>The wider correction had to improve recovery in both confirmed groups at one-sided
        p ≤ 0.05, preserve injection recovery and avoid extra passes in every negative group.
        The exact test counts stars where the two methods disagree.</p>
      {blind.pairs.CONFIRMED_UNSEEN.n < 5 && <p>Too few unscreened confirmed hosts.
        At least five gains and no losses would be needed even in the best case.</p>}
      {!blind.passed && <p><b>Keep 50 ppm.</b> {blind.reasons.map(r => r.replace("CONFIRMED_UNSEEN", "Unscreened group")
        .replace("CONFIRMED", "Confirmed group")).join(" · ")}</p>}
      <p>These hosts are now open for reproduction. A new method needs fresh validation stars.</p>
      {download && <a href="/api/recovery-kit" download>Download CPU replay · code, manifest and decisions ↓</a>}
    </details>
    {ranking && <details>
      <summary>Period selection · development only</summary>
      <p>Six GPU periods plus a short-period CPU proposal, ranked with a Student’s t model on early
        eclipses. Both methods use the 50 ppm limit. Extra passes in the negative groups count against the change.</p>
      <div className="surveyResults">
        <Table headers={["Group","Cases","Original","Trial","Added","Lost"]}
          rows={Object.entries(ranking.groups).map(([kind,v]) => [
            recoveryGroups[kind],v.n,v.original,v.challenger,v.gained,v.lost
          ])}/>
      </div>
      <p>Of {misses.n} wrong-period misses, {misses.unavailable} had no proposal within 0.05% of the correct period.
        The trial found {misses.period_recovered} within the stricter recovery tolerance. Only {misses.passed} passed vetting.</p>
    </details>}
  </>;
}

export function Survey({ data: d, change, Table }) {
  if (!d) return null;
  const g = d.groups,
    noise = d.noise,
    m = d.motion;
  const tests = Object.values(d.tests);
  const bounds = ["1.2–10", "10–60", "60–200"];
  return (
    <section className="surveyBox panel">
      <div className="surveyBar">
        <div>
          <h2>Search coverage</h2>
          <p>{fmt(d.catalog.stars)} targets · Kepler DR25</p>
        </div>
        <div className="distrib">
          <div aria-hidden>
            {Object.keys(color).map((k) => (
              <i
                key={k}
                style={{
                  width:
                    (100 * (d.counts[k] || 0)) / (d.catalog.stars || 1) + "%",
                  background: color[k],
                }}
              />
            ))}
          </div>
          <div>
            {Object.entries(color).map(([k, c]) => (
              <span key={k}>
                <i style={{ background: c }} />
                {labels[k]} <b>{fmt(d.counts[k])}</b>
              </span>
            ))}
          </div>
        </div>
        <a href="#map/coverage">
          Explore sky <ArrowUpRight size={15} />
        </a>
      </div>
      <details>
        <summary>
          Discovery queue &amp; accuracy <ChevronDown size={16} />
        </summary>
        <div className="sAnalysis">
          <div>
            <h3>Target selection</h3>
            <Table
              headers={[
                "Cohort",
                "Eligible",
                "Dispatched",
                "Scanned",
                "Last hour",
              ]}
              rows={["outside", "gap", "outside2", "gap2", "comparison"].map((k) => [
                <button className="accent" onClick={() => change(k)}>
                  {labels[k]} ↗
                </button>,
                ...["size", "assigned", "done", "last_hour"].map((v) =>
                  fmt(g[k]?.[v]),
                ),
              ])}
            />
            <p>
              Clean cohorts require 12+ quarters, G ≤ 16, crowding ≥ 0.85, PSF
              fraction ≥ 0.6 and no match within 60″ in five catalogs and the
              local list of public reports. Tier 2 keeps the coverage and match
              checks, with G ≤ 17, crowding ≥ 0.75 and PSF fraction ≥ 0.4.
              Scans include earlier runs. Dispatch counts retain the original cohort.
            </p>
            <div className="ticketGrid">
              {Object.entries(d.allocation).map(([k, v]) => (
                <span key={k}>
                  {labels[k]} <b>{v}%</b>
                </span>
              ))}
            </div>
            <p>
              Target shares apply to new assignments. One in ten gap or outside
              slots samples comparable stars. Archive speeds differ and
              unavailable groups are backfilled.
            </p>
            {d.transfers && (
              <p>
                Kepler download trial · {d.transfers.state} ·{" "}
                {d.transfers.windows.length} complete windows ·{" "}
                {d.transfers.accepted} approved slots. Errors trigger backoff.
              </p>
            )}
            <h3>Independent follow-up</h3>
            <p>
              {fmt(d.plans)} stars with frozen predictions ·{" "}
              {fmt(d.outcomes["Repeated at predicted times"])} repeated ·{" "}
              {fmt(d.outcomes["Sensitive miss"])} sensitive misses. Only
              observations made after registration count.
            </p>
            <h3>Slow motion · ZTF</h3>
            <p>
              {fmt(m.fields)} field runs · {fmt(m.tracks)} tracks for inspection
              · {fmt(m.links)} possible links across nights. Recovered{" "}
              {ratio(m.control)} artificial moving sources with a peak of six
              times the pixel noise in registered images. This measures one
              brightness.
            </p>
            {m.deferred > 0 && (
              <p>
                {fmt(m.deferred)} archive jobs deferred for retry. Incomplete
                observations stay out of the totals above.
              </p>
            )}
            {m.partial?.length > 0 && (
              <details>
                <summary>
                  Partial fields · {m.partial.length} <ChevronDown size={16} />
                </summary>
                <Table
                  headers={["Night · RA · Dec · width", "Frames", "Peaks"]}
                  rows={m.partial.map((r) => [
                    <a
                      href={"/api/partial?id=" + r.digest}
                      className="accent"
                      target="_blank"
                      rel="noreferrer"
                    >
                      {r.key} ↗
                    </a>,
                    r.frames + " / " + r.requested,
                    r.tracks,
                  ])}
                />
              </details>
            )}
          </div>
          <div>
            <h3>Blind recovery on real light curves</h3>
            <Table
              headers={["Earth radii", ...bounds.map((v) => v + " d")]}
              rows={Object.entries(d.bins).map(([r, bin]) => [
                Number(r),
                ...bounds.map((v) => ratio(bin[v])),
              ])}
            />
            <p>
              Recovered / injected at the correct period, including the screen’s
              holdout checks. Missing stellar measurements use an assumed star.
              Dashes mark empty cells. Rates pool the original and deterministic
              grids. The data export separates both versions.
            </p>
            <Table
              headers={["Challenge", "Screen", "95% interval", "CPU review¹"]}
              rows={[
                "planet",
                "inverse",
                "scramble",
                "block",
                "binary",
                "blend",
              ].map((k) => [
                labels[k],
                ratio(d.trials[k]),
                ci(d.trials[k]) + (d.trials[k]?.n ? "%" : ""),
                ratio(d.cpu[k]),
              ])}
            />
            <p>
              For controls, fewer passes are better. Wilson intervals assume
              independent stars. ¹ CPU results cover selected short-period
              survivors only.
            </p>
            {d.diagnostics && (
              <>
                <h3>GPU checks on shortlisted signals</h3>
                <p>
                  {fmt(d.diagnostics.done)} of {fmt(d.diagnostics.eligible)} reports complete
                  {" · "}{fmt(d.diagnostics.errors)} awaiting retry.
                  Open a star to inspect its fixed-period noise and injection trials.
                </p>
              </>
            )}
            {d.null_search && <SearchControls run={d.null_search} Table={Table}
              windows={d.calibration?.noise_version === d.null_search.version && d.calibration.windows}
              audit={d.calibration?.noise_version === d.null_search.version && d.calibration.noise} />}
            {d.panel && (
              <>
                <h3>Kepler evaluation panel</h3>
                <p>
                  1.2–7 days · Standard Kepler long-cadence light curves (LLC).
                  Each host uses two quarters from Q9–Q11 and two from Q12–Q14.
                  These rates cover this detector comparison only. Long-period
                  recovery and full KBONUS-BKG survey completeness remain separate.
                </p>
                <p>
                  {d.panel.state} · {fmt(d.panel.completed)} scored out of{" "}
                  {fmt(Object.values(d.panel.counts).reduce((a,b) => a+b, 0) - d.panel.reserved)} hosts
                  {" · "}{fmt(d.panel.excluded ?? 0)} excluded for coverage
                  {" · "}{fmt(d.panel.failures)} awaiting retry · {fmt(d.panel.reserved)} assigned to the timing holdout.
                  Updated {stamp(d.panel.stamp)} UTC.
                </p>
                {d.panel.excluded > 0 && (
                  <details>
                    <summary>Coverage exclusions</summary>
                    <p>
                      {Object.entries(d.panel.exclusion_reasons).map(([reason, n]) =>
                        fmt(n) + " × " + reason).join(" · ")}
                    </p>
                    <p>
                      {Object.entries(d.panel.excluded_by_class).map(([category, n]) =>
                        fmt(n) + " × " + category).join(" · ")}
                    </p>
                    <p>
                      Rates use scored hosts only. Excluded hosts keep their place
                      in the roster and contribute no detector outcomes.
                    </p>
                  </details>
                )}
                <p>
                  The roster includes {fmt(d.panel.counts.CONFIRMED)} confirmed planet hosts,{" "}
                  {fmt(d.panel.counts["FALSE POSITIVE"])} false positives, {fmt(d.panel.counts.EB)} eclipsing
                  binaries and {fmt(d.panel.counts.COMPARISON)} matched comparison stars.{" "}
                  {fmt(d.panel.overlap)} had earlier survey screens. Reserved stars are excluded
                  from this comparison.
                </p>
                {d.panel.rates.length > 0 && (
                  <PanelResults rates={d.panel.rates} Table={Table} />
                )}
                {d.timing?.panel === d.panel.version && d.timing && (
                  <details>
                    <summary>Timing experiment · {d.timing.hosts} development stars</summary>
                    <p>Same initial fit and vetting, two limits on the timing correction. Every original
                      measurement had to reproduce before inclusion. This stage excluded the holdout.</p>
                    <div className="surveyResults">
                      <Table headers={["Group","Cases",...d.timing.ppm.map(n=>n+" ppm"),"Added","Lost"]}
                        rows={Object.entries(d.timing.pairs).map(([kind,v])=>[
                          recoveryGroups[kind] || kind,
                          v.n,v.original,v.wider,v.gained,v.lost])}/>
                    </div>
                    <p>For planets, counts measure recovery at the expected period. For other groups they count
                      signals that passed. More passes on negatives are a warning. These development results
                      do not change the live detector.</p>
                  </details>
                )}
                {d.timing?.panel === d.panel.version && d.timing?.methods && (
                  <CandidateSearch report={d.timing.methods} Table={Table} />
                )}
                {d.timing?.panel === d.panel.version && d.timing && <Holdout timing={d.timing} Table={Table} />}
                {d.calibration?.panel_version === d.panel.version && (
                  <details>
                    <summary>Missed planets · {d.calibration.panel.CONFIRMED.missed} confirmed hosts</summary>
                    <div className="surveyResults">
                      <Table headers={["Period found", "Confirmed", "Injected"]}
                        rows={["At target period, vetoed", "Within 1% of target", "Half or double period", "Other period"].map(label =>
                          [label, ...["CONFIRMED","PLANET"].map(kind => fmt(d.calibration.panel[kind].reasons[label]))])} />
                    </div>
                    <p>Rows are exclusive. The first uses the benchmark’s 0.02% period tolerance.
                      Both searches missed {fmt(d.calibration.panel.CONFIRMED.paired.neither)} known planets.
                      {" "}Only fOrbit recovered {d.calibration.panel.CONFIRMED.paired.station_only} and only the BLS reference recovered{" "}
                      {d.calibration.panel.CONFIRMED.paired.baseline_only}.</p>
                    <p>Flags on missed confirmed hosts can overlap.{" "}
                      {Object.entries(d.calibration.panel.CONFIRMED.flags).map(([key,n]) => key+" ("+n+")").join(" · ")}</p>
                    <a href="/api/panel-misses" download="kepler-panel-misses.json">
                      Download matched periods and rejection flags
                    </a>
                  </details>
                )}
                <p>
                  Passes on comparison stars need
                  investigation. Simulated cases share hosts and are reported separately.
                </p>
              </>
            )}
            {d.vetting && (
              <>
                <h3>Binary and blend checks</h3>
                <Table
                  headers={["Injection", "No flag", "Flagged", "Incomplete"]}
                  rows={["planet", "binary", "blend"].map((k) => {
                    const row = d.vetting.counts[k];
                    return [
                      k === "planet" ? "Planet" : labels[k],
                      ...["clear", "flagged", "incomplete"].map((state) =>
                        row ? fmt(row[state] || 0) : "—",
                      ),
                    ];
                  })}
                />
                <p>
                  New simulations that passed CPU review at the injected period.
                  A repeated second dip or a deeper signal in the wide aperture
                  puts the case on hold. Missing coverage also pauses review. A
                  dash means no eligible trials yet.
                </p>
              </>
            )}
            {d.nasa && (
              <>
                <h3>NASA injection stress test</h3>
                <Table
                  headers={[
                    "Group",
                    "Screen passes",
                    "Right period",
                    "Missing",
                  ]}
                  rows={d.nasa.tests.map((x) => [
                    ["On target", "Off target", "Binary"][x.group - 1],
                    x.passes + " / " + x.n,
                    x.matched,
                    x.missing,
                  ])}
                />
                <p>
                  Bright injections, four quarters and a separate reduction. A
                  pass on a contaminant flags a risk.{" "}
                  <a
                    href="/api/challenge"
                    className="accent"
                    target="_blank"
                    rel="noreferrer"
                  >
                    Inspect the sample ↗
                  </a>
                </p>
              </>
            )}
            <h3>False alarms</h3>
            <p>
              {noise.n
                ? ratio(noise) +
                  " noise controls passed. The 95% interval spans " +
                  ci(noise, 100000) +
                  " per 100,000."
                : "Waiting for noise controls."}{" "}
              Blends and eclipses are separate challenges.
            </p>
            <p>
              {fmt(d.review)} CPU review flags among {fmt(d.scanned)} searched
              stars ({d.review_per_million ?? "—"} per million).{" "}
              {tests.filter((t) => t.adjusted <= 0.05).length} of {tests.length}{" "}
              eligible screen leads pass the exploratory 5% multiple-testing
              threshold. These estimates cannot establish a planet.
              {d.resolution && (
                <>
                  {" "}
                  {fmt(d.resolution.limited)} are limited by control counts.
                  Even the most permissive rank needs at least{" "}
                  {fmt(d.resolution.last_rank_min)} comparable controls per
                  family with zero exceedances. The largest available minimum is{" "}
                  {fmt(d.resolution.best_null_n)}.
                </>
              )}
            </p>
          </div>
        </div>
        <small>
          Survey snapshot {stamp(d.catalog.stamp)} UTC · Latest challenge{" "}
          {stamp(d.latest_trial) || "pending"} ·{" "}
          <a
            className="accent"
            href="/api/survey"
            target="_blank"
            rel="noreferrer"
          >
            Inspect source hashes and counts ↗
          </a>
        </small>
      </details>
    </section>
  );
}
export function Coverage({ s, Table }) {
  const v = s.coverage;
  if (!v) return <p>Coverage has not been indexed for this star.</p>;
  const d = v.details,
    e = v.evidence,
    t = v.near?.tic?.[0],
    a = v.adjustment;
  const sources = [
    [
      "NASA ADS",
      "https://ui.adsabs.harvard.edu/search/q=" +
        encodeURIComponent('full:"KIC ' + s.kic + '"'),
    ],
    [
      "SIMBAD",
      "https://simbad.cds.unistra.fr/simbad/sim-coo?Coord=" +
        encodeURIComponent(s.ra + " " + (s.dec >= 0 ? "+" : "") + s.dec) +
        "&Radius=60&Radius.unit=arcsec",
    ],
    [
      "VizieR",
      "https://vizier.cds.unistra.fr/viz-bin/VizieR?-c=" +
        encodeURIComponent(s.ra + " " + s.dec) +
        "&-c.rs=60",
    ],
    [
      "ExoFOP",
      "https://exofop.ipac.caltech.edu/tess/target.php?id=" +
        encodeURIComponent(t?.tic || "KIC " + s.kic),
    ],
    [
      "DR25 definitions",
      "https://exoplanetarchive.ipac.caltech.edu/docs/API_keplerstellar_columns.html",
    ],
  ];
  return (
    <div className="prior">
      <h3>
        {labels[v.dr]} · {labels[v.bucket]}
      </h3>
      <p>
        {v.gaia || "Gaia ID unavailable"}
        {t ? " · nearest TIC " + t.tic + " at " + t.arcsec + "″" : ""} ·
        snapshot {v.stamp.slice(0, 10)}
      </p>
      <h3>Kepler quarters · KBONUS</h3>
      <div className="quarters">
        {[...(v.quarters || "")].map((x, i) => (
          <span
            key={i}
            title={x === "1" ? "PSF data available" : "No PSF data"}
            className={x === "1" ? "has" : ""}
          >
            {i}
          </span>
        ))}
      </div>
      <p>
        {d.days
          ? d.days.toFixed(1) +
            " days in DR25 · " +
            (d.duty == null
              ? "Duty unknown"
              : (d.duty * 100).toFixed(1) + "% duty cycle")
          : "No DR25 baseline recorded."}{" "}
        {s.visit
          ? "TESS sectors " + (s.visit.sectors.join(", ") || "none listed")
          : "TESS coverage pending."}
      </p>
      {d.codes && (
        <details>
          <summary>
            DR25 search by transit duration <ChevronDown size={15} />
          </summary>
          <Table
            headers={["Duration", "Processing", "MES threshold", "CDPP · ppm"]}
            rows={v.hours.map((h, i) => [
              h + " h",
              { 0: "Completed", 1: "Cut short", 2: "Unattempted" }[
                d.codes[i]
              ] || "Unknown",
              d.threshold[i]?.toFixed(2) ?? "—",
              d.cdpp[i]?.toFixed(1) ?? "—",
            ])}
          />
        </details>
      )}
      <h3>Our search</h3>
      <p>
        {v.searched?.trials
          ? fmt(v.searched.trials) +
            " period trials · 0.7–" +
            (v.searched.extended ? 300 : 60) +
            " d" +
            (v.searched.masked ? " · masked repeat" : "") +
            " · " +
            stamp(v.searched.stamp) +
            " UTC"
          : s.run?.status || "No recorded search yet."}
      </p>
      <p>
        Short-period refits test 1.2, 1.92, 2.64, 3.6, 5.04 and 6.96 hours.
        Longer-period refits use 2.4 to 14.4 hours. A completed grid can still
        miss a transit.
      </p>
      <h3>Signal matches · 60″ or same KIC</h3>
      {v.links.length ? (
        <Table
          headers={["Catalog", "Object", "Distance", "Period · d", "Ratio"]}
          rows={v.links.map((r) => [
            r.source.toUpperCase(),
            r.url ? (
              <a
                href={r.url}
                className="accent"
                target="_blank"
                rel="noreferrer"
              >
                {r.label} ↗
              </a>
            ) : (
              r.label
            ),
            r.arcsec == null ? "Same KIC" : r.arcsec + "″",
            r.period?.toFixed(5) || "—",
            r.ratio?.toPrecision(3) || "—",
          ])}
        />
      ) : (
        <p>
          No overlap in KOI, TCE, TOI, confirmed planet and published Kepler
          binary lists. Other searches may have covered this target.
        </p>
      )}
      {e?.log_bayes && (
        <>
          <h3>Robustness · {e.period.toFixed(6)} d</h3>
          <p>
            {fmt(e.n)} transits across {e.quarters} quarters. Minimum S/N after
            omitting any event {e.delete_one_min_snr}. Quarter bootstrap 95%
            depth interval {e.quarter_interval.join(" – ")} ppm. Sign-flip tail{" "}
            {e.sign_tail.toPrecision(3)}.
          </p>
          <Table
            headers={[
              "Prior width · ppm",
              "Dip vs flat",
              "Dip vs alternating",
              "Secondary vs flat",
            ]}
            rows={e.log_bayes.map((r) => [
              r.prior_ppm,
              r.constant_vs_flat,
              r.constant_vs_alternating,
              r.secondary_vs_flat,
            ])}
          />
          <p>
            Natural log Bayes factors for fixed times and Gaussian event errors.
            Positive favors the first model. Selection, blends and correlated
            noise limit their interpretation.
          </p>
        </>
      )}
      <p>
        {a
          ? "Screen control tail " +
            a.tail.toPrecision(3) +
            " · adjusted " +
            a.adjusted.toPrecision(3) +
            " across searched stars. Missing comparison families receive a tail of 1."
          : "No eligible periodic screen test for a multiplicity adjustment."}
      </p>
      {v.resampling && (v.resampling.signals || [v.resampling]).map((signal) => (
        <React.Fragment key={signal.branch || "original"}>
          <h3>GPU noise checks · {signal.period.toFixed(6)} d</h3>
          <div className="surveyResults">
            <Table headers={["Model", "As strong", "Injected ≥ 5σ"]}
              rows={[["quarter_shift","Quarter shifts"], ["moving_block","48 samples"]].map(([key,title]) => {
                const row = signal.result[key];
                return [title, fmt(row.exceedances), fmt(row.residual_injected_above_5 ?? row.injected_above_5)]
              })} />
            {signal.result.replaced != null && (
              <>
                <h3>Effect of retaining the signal</h3>
                <Table headers={["Both splits ≥ 5σ", "Retained", "Masked"]}
                  rows={[["quarter_shift","Quarter shifts"], ["moving_block","48 samples"]].map(([key,title]) => {
                    const row = signal.result[key];
                    return [title, fmt(row.retained_above_5), fmt(row.residual_above_5)]
                  })} />
                <p>
                  The masked series replaces {fmt(signal.result.replaced)} samples around
                  this signal with off-event blocks from the same quarter. Other signals
                  and systematics can remain. Injections use this masked series.
                </p>
              </>
            )}
          </div>
          <p>
            {fmt(signal.result.quarter_shift.n)} trials per model at the selected transit times.
            “As strong” counts retained-signal trials whose lower split score reached
            the observed minimum. Box injections use {fmt(Math.round(signal.injection_ppm))} ppm
            and must reach a nominal 5σ in both splits. This cannot establish a survey-wide
            false alarm rate or independently confirm a planet.
          </p>
        </React.Fragment>
      ))}
      {v.centroids && (
        <p>
          Across {v.centroids.n} covered pixel checks the median offset was{" "}
          {v.centroids.median}″. {v.centroids.outside} exceeded 4″, with a
          maximum of {v.centroids.maximum}″.
        </p>
      )}
      {v.review && (
        <div className="hold">
          <h3>{v.review.status}</h3>
          <ul>
            {v.review.blockers.map((item) => (
              <li key={item}>{item}</li>
            ))}
          </ul>
          <p>
            Screening cautions only. Review pixel offsets above 4″ and secondary
            features before drawing conclusions.
          </p>
        </div>
      )}
      <h3>Check prior reports</h3>
      <div className="references">
        {sources.map(([label, url]) => (
          <a key={label} href={url} rel="noreferrer" target="_blank">
            {label} ↗
          </a>
        ))}
      </div>
      <p>
        Review nearby sources, aliases and publications before reporting
        anything new.
      </p>
    </div>
  );
}
export function Forecast({ s, Table }) {
  const p = s.coverage?.plan;
  if (!p) return null;
  return (
    <div className="prior">
      <h3>Registered prediction</h3>
      <p>
        Frozen {stamp(p.created)} UTC ·{" "}
        {p.outcome?.status || "Awaiting observations"}
      </p>
      <p>
        Formal timing error uses the fitted epoch and period covariance plus
        measured scatter. The half-window includes half a transit, three timing
        errors and an extra hour for baseline. Local visibility still needs
        checking.
      </p>
      <Table
        headers={["Midpoint · UTC", "Timing σ", "Half-window"]}
        rows={p.windows
          .slice(0, 5)
          .map((w) => [
            w.time.replace("T", " "),
            w.sigma_min == null ? "—" : w.sigma_min + " min",
            w.half_window_min == null ? "—" : w.half_window_min + " min",
          ])}
      />
      <a
        className="accent"
        download={"KIC-" + s.kic + "-plan.json"}
        href={"/api/plan?id=" + p.id}
      >
        <Download size={15} /> Download observation plan
      </a>
      <code className="sDigest">{p.id}</code>
      {p.external.map((r) => (
        <p key={r.input}>
          {r.instrument} · {r.points} measurements · {r.kind} ·{" "}
          {r.post_registration ? "After registration" : "Historical"}
        </p>
      ))}
    </div>
  );
}
