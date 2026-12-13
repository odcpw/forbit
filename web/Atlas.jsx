import React, { useEffect, useMemo, useRef, useState } from "react";
import { useLayer, Legend, drawSurvey } from "./CoverageMap";
import { Vector3, PerspectiveCamera } from "three";
import {
  Crosshair,
  Minus,
  Plus,
  LocateFixed,
  ArrowUpRight,
  ChevronDown,
} from "lucide-react";
import { get, stamp, fmt, Stamp } from "./shared";

const D = Math.PI / 180;
const wrap = (x) => ((x % 360) + 360) % 360;
const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
const vec = (a, b) =>
  new Vector3(
    -Math.sin(a * D) * Math.cos(b * D),
    Math.sin(b * D),
    -Math.cos(a * D) * Math.cos(b * D),
  );
const newView = (row) => ({
  a: row.ra,
  b: row.dec,
  fov: row.fresh ? 2 : row.source === "ztf" ? 0.61 : 15,
});
const mint = "#68f6d5",
  gold = "#ffc477";
const formatFov = (n) =>
  n < 1 / 60
    ? (n * 3600).toFixed(1) + "″"
    : n < 1
      ? (n * 60).toFixed(1) + "′"
      : n.toFixed(2) + "°";

function draw(canvas, view, sky, sel, hit) {
  const c = canvas.getContext("2d"),
    w = canvas.clientWidth,
    h = canvas.clientHeight,
    dpr = Math.min(2, devicePixelRatio);
  if (w * h === 0) return;
  if (
    canvas.width !== Math.round(w * dpr) ||
    canvas.height !== Math.round(h * dpr)
  ) {
    canvas.width = w * dpr;
    canvas.height = h * dpr;
  }
  c.setTransform(dpr, 0, 0, dpr, 0, 0);
  c.clearRect(0, 0, w, h);
  const { a, b, fov } = view,
    aspect = w / h;
  const vfov =
    (Math.atan(Math.tan((fov * D) / 2) / Math.min(aspect, 1)) * 2) / D;
  const cam = new PerspectiveCamera(vfov, aspect, 0.000001, 10);
  cam.lookAt(vec(a, b));
  cam.updateMatrixWorld();
  const project = (ra, dec) => {
    const pt = vec(ra, dec).applyMatrix4(cam.matrixWorldInverse);
    if (pt.z >= 0) return null;
    pt.applyMatrix4(cam.projectionMatrix);
    if (Math.max(Math.abs(pt.x), Math.abs(pt.y)) > 1.2) return null;
    return [((pt.x + 1) * w) / 2, ((1 - pt.y) * h) / 2];
  };
  const circle = (x, y, r, color, fill = false) => {
    c.beginPath();
    c.arc(x, y, r, 0, Math.PI * 2);
    c.strokeStyle = c.fillStyle = color;
    fill ? c.fill() : c.stroke();
  };
  function line(p, q, color) {
    c.beginPath();
    c.moveTo(...p);
    c.lineTo(...q);
    c.strokeStyle = color;
    c.stroke();
  }
  const step =
    [
      0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10,
      15, 30,
    ].find((s) => s >= fov / 6) || 30;
  c.lineWidth = 1;
  c.font = "11px monospace";
  const span = Math.min(180, fov * Math.max(aspect, 1 / aspect) * 1.7);
  for (const meridian of [true, false]) {
    const r = meridian ? a : b;
    const n = Math.min(50, Math.ceil(span / step));
    for (let j = -n; j <= n; j++) {
      let k = (Math.round(r / step) + j) * step,
        prev = null,
        label;
      if (!meridian && Math.abs(k) > 90) continue;
      for (let i = -50; i <= 50; i++) {
        const ra = meridian ? k : a + (i * span) / 50,
          dec = meridian ? b + (i * span) / 50 : k;
        const p = Math.abs(dec) <= 90 ? project(ra, dec) : null;
        if (prev && p) line(prev, p, "#729fbe25");
        if (
          p &&
          Math.abs(meridian ? p[1] - 24 : p[0] - 16) < (label?.diff ?? Infinity)
        )
          label = { p, diff: Math.abs(meridian ? p[1] - 24 : p[0] - 16) };
        prev = p;
      }
      if (label && label.diff < 50) {
        const [x, y] = label.p;
        c.fillStyle = "#74909f";
        c.fillText(
          (meridian ? wrap(k) : k).toFixed(
            Math.max(0, Math.ceil(-Math.log10(step))),
          ) + "°",
          meridian ? x + 5 : 12,
          meridian ? 22 : y - 5,
        );
      }
    }
  }
  const dot = (ra, dec, size, color) => {
    const p = project(ra, dec);
    if (!p) return;
    const [x, y] = p;
    if (size > 1) {
      let g = c.createRadialGradient(x, y, 0, x, y, 5 * size);
      g.addColorStop(0, "#88d0ff68");
      g.addColorStop(1, "#367dd100");
      circle(x, y, 5 * size, g, true);
    }
    circle(x, y, size, color, true);
  };
  for (const [ra, dec, mag] of sky.stars || [])
    dot(ra, dec, 0.48 + (6.3 - mag) ** 1.6 * 0.13, "#dfefffdd");
  for (const [ra, dec, z] of sky.field?.stars || [])
    dot(ra, dec, clamp(Math.log10(z) * 1.04, 0.65, 3.3), "#deefffdd");
  if (!sky.layer.active && sel.tile)
    for (const [ra, dec] of sky.tile || []) dot(ra, dec, 1.4, "#77dfef");
  if (!sky.layer.active && fov < 2 && sel.source === "kepler") {
    for (const [ra, dec, g, k] of sky.nearby || []) {
      dot(ra, dec, clamp((20 - g) * 0.53, 0.68, 4), "#d6eaffea");
      const p = project(ra, dec);
      if (k && p && fov < 0.025) {
        c.fillStyle = "#99b6cf";
        c.font = "11px monospace";
        c.fillText("KIC " + k, p[0] + 9, p[1] + 14);
      }
    }
  }
  hit.current = [];
  const occupied = [];
  function target(row, ra, dec, text, color, active, index = null) {
    const p = project(ra, dec);
    if (!p) return;
    const [x, y] = p;
    hit.current.push({ x, y, row, index });
    circle(x, y, active ? 12 : 6, color);
    circle(x, y, 2.1, color, true);
    if (active) {
      circle(x, y, 18, color + "59");
      for (let s of [-1, 1]) {
        line([x + s * 8, y], [x + s * 22, y], color);
        line([x, y + s * 8], [x, y + s * 22], color);
      }
    }
    if (
      text &&
      (active ||
        !occupied.some(
          ([m, n]) => Math.abs(m - x) < 140 && Math.abs(n - y) < 30,
        ))
    ) {
      c.fillStyle = color;
      c.font = (active ? "bold " : "") + "12px monospace";
      c.textAlign = x > w - 170 ? "right" : "left";
      c.shadowColor = "#02080e";
      c.shadowBlur = 6;
      c.fillText(text, x + (x > w - 170 ? -17 : 17), y - 13);
      c.shadowBlur = 0;
      c.textAlign = "left";
      occupied.push([x, y]);
    }
  }
  if (sky.layer.active) drawSurvey(c, cam, w, h, sky.layer, fov, hit);
  if (sky.stack && !sky.layer.active) {
    const st = sky.stack,
      r = st.side_arcsec / 7200,
      dx = r / Math.cos(st.dec * D);
    const corners = [
      [-1, -1],
      [1, -1],
      [1, 1],
      [-1, 1],
      [-1, -1],
    ].map(([a, b]) => project(st.ra + a * dx, st.dec + b * r));
    c.setLineDash([6, 5]);
    for (let j = 1; j < corners.length; j++)
      if (corners[j - 1] && corners[j])
        line(corners[j - 1], corners[j], "#ad98ffbc");
    c.setLineDash([]);
    for (const t of st.tracks) {
      const pt = project(t.ra, t.dec);
      if (pt) circle(...pt, 8, "#cdabff");
    }
  }
  const ordered = [...(sky.points || [])].sort(
    (x, y) => (y.id === sel.id) - (x.id === sel.id),
  );
  for (const row of ordered) {
    if (sky.layer.active && (row.id !== sel.id || row.source === "ztf"))
      continue;
    if (row.id === sel.id && sky.field?.tracks.length) continue;
    target(
      row,
      row.ra,
      row.dec,
      row.name,
      row.source === "ztf" ? gold : mint,
      row.id === sel.id,
    );
  }
  const tracks = sky.layer.active ? [] : sky.field?.tracks || [];
  for (const [i, tr] of tracks.entries()) {
    let prev = null;
    for (const [ra, dec] of tr.path) {
      const p = project(ra, dec);
      if (p) {
        if (prev) line(prev, p, gold);
        circle(...p, 2.5, gold, true);
      }
      prev = p;
    }
    target(sel, ...tr.path[0].slice(0, 2), tr.name, gold, i === sel.index, i);
  }
  for (const u of [-1, 1]) {
    line([w / 2 + u * 8, h / 2], [w / 2 + u * 16, h / 2], "#cee9ff77");
    line([w / 2, h / 2 + u * 8], [w / 2, h / 2 + u * 16], "#cee9ff77");
  }
}

export default function Atlas({ initial, onRun, tick }) {
  const layer = useLayer(tick);
  const wide = { a: 291.6, b: 44.5, fov: 15 };
  const [sel, setSel] = useState({ ...initial, index: initial.index ?? 0 }),
    [v, setV] = useState(layer.active ? wide : newView(initial));
  const [stars, setStars] = useState([]),
    [sky, setSky] = useState({}),
    [error, setError] = useState(false),
    [report, setReport] = useState(null);
  const can = useRef(),
    hit = useRef([]),
    moves = useRef(new Map()),
    startPt = useRef(null),
    drag = useRef(null),
    drawState = useRef(null),
    raf = useRef(0);
  useEffect(() => {
    const abort = new AbortController();
    get("/stars.json", abort.signal)
      .then(setStars)
      .catch(() => {
        if (!abort.signal.aborted) setError(true);
      });
    return () => abort.abort();
  }, []);
  useEffect(() => {
    const abort = new AbortController();
    const eid = encodeURIComponent(sel.id);
    Promise.all([
      get("/api/sky?id=" + eid, abort.signal),
      sel.pending
        ? null
        : get("/api/run?id=" + eid, abort.signal).catch(() => null),
      sel.tile
        ? get("/api/tile?id=" + encodeURIComponent(sel.tile), abort.signal).catch(
            () => null,
          )
        : null,
    ])
      .then(([data, r, tile]) => {
        if (sel.fresh) data.points.unshift(sel);
        if (tile) data.tile = tile.sky;
        setSky(data);
        setReport(r);
        setError(false);
      })
      .catch(() => {
        if (!abort.signal.aborted) setError(true);
      });
    return () => abort.abort();
  }, [sel.id, tick]);
  const field = sky.field?.id === sel.id ? sky.field : null;
  const run = report?.id === sel.id ? report : null;
  const track = field?.tracks[sel.index],
    measure = run?.result.tracks?.[sel.index];
  const px = run?.checks.pixel?.result ?? run?.checks.pixel_gpu?.result;
  const zoom = (factor) =>
    setV((p) => ({ ...p, fov: clamp(p.fov * factor, 0.004, 122) }));
  useEffect(() => {
    const canvas = can.current;
    const wheel = (e) => {
      e.preventDefault();
      zoom(Math.exp(clamp(e.deltaY * 0.002, -0.5, 0.5)));
    };
    canvas.addEventListener("wheel", wheel, { passive: false });
    return () => canvas.removeEventListener("wheel", wheel);
  }, []);
  drawState.current = { v, sky, field, stars, layer, sel };
  const scheduleDraw = () => {
    if (raf.current) return;
    raf.current = requestAnimationFrame(() => {
      raf.current = 0;
      const cur = drawState.current;
      if (can.current && cur)
        draw(
          can.current,
          cur.v,
          { ...cur.sky, field: cur.field, stars: cur.stars, layer: cur.layer },
          cur.sel,
          hit,
        );
    });
  };
  useEffect(() => {
    const ro = new ResizeObserver(scheduleDraw);
    ro.observe(can.current);
    return () => {
      ro.disconnect();
      if (raf.current) {
        cancelAnimationFrame(raf.current);
        raf.current = 0;
      }
    };
  }, []);
  useEffect(() => {
    scheduleDraw();
  }, [
    sky,
    v,
    sel,
    stars,
    layer.active,
    layer.atlas,
    layer.updates,
    layer.filter,
    layer.prior,
  ]);
  const optionList = useMemo(
    () =>
      (sky.points || [sel]).slice(0, 20000).map((x) => (
        <option key={x.id} value={x.id}>
          {x.name} · {x.ra.toFixed(2)}°
        </option>
      )),
    [sky.points, sel.id],
  );
  function revealMap() {
    if (matchMedia("(max-width:860px)").matches) {
      can.current.scrollIntoView({
        behavior: matchMedia("(prefers-reduced-motion: reduce)").matches
          ? "instant"
          : "smooth",
        block: "start",
      });
    }
  }
  function select(row, i = 0, close = false) {
    if (row.source === "ztf") layer.set(false);
    const s = { ...row, index: i };
    setSel(s);
    if (close) revealMap();
    const tr = field?.id === row.id && field?.tracks[i];
    setV(
      close && tr
        ? { a: tr.path[0][0], b: tr.path[0][1], fov: 0.075 }
        : newView(row),
    );
  }
  function move(e) {
    const m = moves.current,
      old = m.get(e.pointerId);
    if (!old) return;
    const next = [e.clientX, e.clientY];
    if (m.size > 1) {
      const pt = Array.from(m.entries()).find(([id]) => id !== e.pointerId)[1],
        dist = (x) => Math.hypot(pt[0] - x[0], pt[1] - x[1]);
      zoom((dist(old) + 1) / (dist(next) + 1));
      drag.current = true;
    } else {
      const dx = next[0] - old[0],
        dy = next[1] - old[1];
      const dim =
        Math.min(can.current.clientWidth, can.current.clientHeight) || 1;
      if (
        !drag.current &&
        startPt.current &&
        Math.hypot(next[0] - startPt.current[0], next[1] - startPt.current[1]) >=
          4
      ) {
        drag.current = true;
      }
      if (drag.current && (dx || dy)) {
        setV((p) => {
          const step = p.fov / dim;
          return {
            ...p,
            a: wrap(p.a + (dx * step) / Math.max(0.1, Math.cos(p.b * D))),
            b: clamp(p.b + dy * step, -89.9, 89.9),
          };
        });
      }
    }
    m.set(e.pointerId, next);
  }
  function up(e) {
    moves.current.delete(e.pointerId);
    if (drag.current || e.type === "pointercancel") return;
    const rect = can.current.getBoundingClientRect(),
      dist = (m) =>
        Math.hypot(e.clientX - rect.left - m.x, e.clientY - rect.top - m.y);
    const nearest = hit.current
      .filter((x) => dist(x) < 23)
      .sort((x, y) => dist(x) - dist(y))[0];
    if (nearest?.kic) {
      const row = sky.points?.find((r) => r.name === "KIC " + nearest.kic) || {
        id: "kic-" + nearest.kic,
        name: "KIC " + nearest.kic,
        source: "kepler",
        status: nearest.label,
        ra: nearest.ra,
        dec: nearest.dec,
        pending: true,
      };
      setSel({ ...row, index: 0 });
      setV({ a: row.ra, b: row.dec, fov: Math.min(v.fov, 0.13) });
      return;
    }
    if (layer.active && !nearest) {
      setV({
        a: wrap(
          v.a -
            ((e.clientX - rect.left - rect.width / 2) * v.fov) /
              Math.min(rect.width, rect.height) /
              Math.max(0.1, Math.cos(v.b * D)),
        ),
        b: clamp(
          v.b -
            ((e.clientY - rect.top - rect.height / 2) * v.fov) /
              Math.min(rect.width, rect.height),
          -89.9,
          89.9,
        ),
        fov: Math.max(0.004, v.fov * 0.22),
      });
      return;
    }
    if (nearest)
      select(nearest.row, nearest.index ?? 0, nearest.index !== null);
  }
  return (
    <main className="atlas">
      <div className="mapCanvas">
        <canvas
          aria-label="Equatorial sky map. Drag to pan and scroll or pinch to zoom"
          ref={can}
          onPointerDown={(e) => {
            can.current.setPointerCapture(e.pointerId);
            moves.current.set(e.pointerId, [e.clientX, e.clientY]);
            startPt.current = [e.clientX, e.clientY];
            drag.current = moves.current.size > 1;
          }}
          onPointerMove={move}
          onPointerUp={up}
          onPointerCancel={up}
          onDoubleClick={() => zoom(0.48)}
        />
        <div className="mapType">
          <strong>{layer.active ? "Kepler coverage" : "Sky map"}</strong>
          <small>Equatorial · North up · East left</small>
        </div>
        <div className="zoom">
          {[
            [Plus, 0.5, "Zoom in"],
            [Minus, 2, "Zoom out"],
            [LocateFixed, 0, "Center field"],
          ].map(([Icon, f, label]) => (
            <button
              className="circle"
              key={label}
              aria-label={label}
              title={label}
              onClick={() => (f ? zoom(f) : select(sel, sel.index))}
            >
              <Icon />
            </button>
          ))}
        </div>
        <div className="coords">
          RA {v.a.toFixed(4)}° &nbsp; Dec {v.b.toFixed(4)}° &nbsp;{" "}
          <b>{formatFov(v.fov)}</b>
        </div>
      </div>
      <aside className="mapSide">
        <Legend
          layer={layer}
          toggle={() => {
            layer.set(!layer.active);
            setV(layer.active ? newView(sel) : wide);
            if (!layer.active && sel.source === "ztf") {
              const k = sky.points?.find((x) => x.id.startsWith("0a0b72"));
              if (k) setSel({ ...k, index: 0 });
            }
            revealMap();
          }}
        />
        <div className="eyebrow">
          <Crosshair size={15} /> Selected observation
        </div>
        <h2>{track?.name || sel.name}</h2>
        <div className="mono muted">
          {sel.fresh ? sel.source : sel.source === "ztf" ? sel.name : "Kepler"}{" "}
          · {sel.status}
        </div>
        <div className="pair">
          <button
            onClick={() =>
              select(
                (sky.points || []).find((x) => x.id.startsWith("0a0b72")) ||
                  sel,
              )
            }
          >
            Kepler field
          </button>
          <button
            onClick={() =>
              select(
                (sky.points || []).find((x) => x.id.startsWith("60ea")) || sel,
              )
            }
          >
            ZTF field
          </button>
        </div>
        <select
          aria-label="Choose observation"
          value={sel.id}
          onChange={(e) => {
            const pick = sky.points?.find((x) => x.id === e.target.value);
            if (pick) select(pick);
          }}
        >
          {optionList}
        </select>
        {field && sky.stack && (
          <div className="slowBox">
            <b>Slow-motion grid</b>
            <p>
              {sky.stack.frames.length} frames · {sky.stack.span.toFixed(2)}{" "}
              hours · {fmt(sky.stack.velocities)} velocities
            </p>
            <p>
              {sky.stack.velocities
                ? sky.stack.min_rate.toFixed(2) +
                  "–8″/h · " +
                  sky.stack.side_arcsec +
                  "″ square · " +
                  sky.stack.tracks.length +
                  " retained tracks"
                : sky.stack.status}
            </p>
            <small>
              Violet border marks the stack. Single-exposure limits{" "}
              {sky.stack.frames.map((m) => m.limit ?? "—").join(" / ")} mag.{" "}
              {sky.stack.control
                ? "Injected source " +
                  (sky.stack.control.recovered ? "recovered" : "missed") +
                  "."
                : ""}
            </small>
            {sky.stack.tracks.map((t, i) => (
              <button
                className="wide"
                key={i}
                onClick={() => setV({ a: t.ra, b: t.dec, fov: 0.015 })}
              >
                {t.matches[0]?.name || "Slow peak " + (i + 1)} ·{" "}
                {Math.hypot(t.east, t.north).toFixed(1)}″/h
              </button>
            ))}
            <a
              className="wide"
              href={"/api/sky?id=" + sel.id}
              target="_blank"
              rel="noreferrer"
            >
              Field measurements ↗
            </a>
          </div>
        )}
        {error ? (
          <p role="alert">Sky data unavailable. Retrying…</p>
        ) : sel.fresh ? (
          <>
            <p>
              {sel.lab
                ? "Position from the evidence packet."
                : stamp(sel.observed) + " UTC · Recorded sky position."}{" "}
              {sel.tile &&
                "Cyan points show stellar positions in the sampled TESS strip."}
            </p>
            <a href={sel.lab ? "#lab" : "#fresh"} className="wide">
              {sel.lab ? "Discovery lab" : "Fresh sky"}{" "}
              <ArrowUpRight size={17} />
            </a>
          </>
        ) : sel.pending ? (
          <p>
            Catalogue position. Open the star profile for its processing
            history.
          </p>
        ) : !run ? (
          <p>Loading coordinates…</p>
        ) : measure ? (
          <>
            <div className="trackChoices">
              {field?.tracks.map((t, i) => (
                <button
                  className={sel.index === i ? "active" : ""}
                  key={i}
                  onClick={() => select(sel, i, true)}
                >
                  {t.name.split(" ")[0]}
                </button>
              ))}
            </div>
            <div className="stamps">
              {measure.observations.map((a, i) => (
                <button
                  title={a.utc + " UTC"}
                  key={i}
                  onClick={() => {
                    setV({ a: a.ra, b: a.dec, fov: 0.044 });
                    revealMap();
                  }}
                >
                  <Stamp pixels={a.stamp} />
                  <small>{a.utc.slice(11, 16)}</small>
                </button>
              ))}
            </div>
            <p>
              {measure.observations.length} detections ·{" "}
              {Math.hypot(measure.east, measure.north).toFixed(2)}″/h
            </p>
            <button
              className="wide"
              onClick={() => select(sel, sel.index, true)}
            >
              Zoom to track <Crosshair size={16} />
            </button>
          </>
        ) : px ? (
          <>
            <div className="pixels">
              <figure>
                <Stamp pixels={px.image} />
                <figcaption>Median flux</figcaption>
              </figure>
              <figure>
                <Stamp pixels={px.difference} center={px.target} />
                <figcaption>Flux difference</figcaption>
              </figure>
            </div>
            <p>
              Kepler Q{px.quarter} · {px.events} windows ·{" "}
              {px.covered
                ? (px.offset ?? "—") + "″ offset"
                : "Outside aperture"}
            </p>
          </>
        ) : (
          <p>
            {sel.source === "kepler"
              ? "This observation has no pixel check yet."
              : "No linked tracks in this field."}
          </p>
        )}
        {sel.source === "kepler" && (
          <button
            className="wide"
            onClick={() => {
              setV({ a: sel.ra, b: sel.dec, fov: 0.019 });
              revealMap();
            }}
          >
            Zoom to nearby stars <Crosshair size={16} />
          </button>
        )}
        {sel.source === "kepler" && (
          <a className="wide" href={"#stars/" + sel.name.split(" ")[1]}>
            Star profile <ArrowUpRight size={17} />
          </a>
        )}
        {!sel.pending && (
          <button className="wide primary" onClick={() => onRun(sel.id)}>
            View evidence <ArrowUpRight size={17} />
          </button>
        )}
        <p className="mapNote">
          Drag to pan, scroll or pinch to zoom. Select a marker or a frame to
          recenter. Positions are at the recorded epochs. Distances are angular.
        </p>
        <small className="muted">
          Bright stars from{" "}
          <a
            href="https://github.com/ofrohn/d3-celestial"
            target="_blank"
            rel="noreferrer"
          >
            D3-Celestial
          </a>
          .{" "}
          {layer.active
            ? "Colors show catalogue or processing status. None establishes novelty."
            : field
              ? field.stars.length + " sources from the first ZTF frame."
              : "Green rings mark searched stars. Close views include KBONUS catalogue neighbors within 0.15°."}
        </small>
      </aside>
    </main>
  );
}
