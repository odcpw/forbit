import React, { useEffect, useState } from "react";
import { Matrix4 } from "three";
import { Layers3 } from "lucide-react";
import { get, fmt } from "./shared";
const labels = [
  "Insufficient data",
  "Outside DR25",
  "Incomplete DR25",
  "Completed DR25",
  "Screened here",
  "Awaiting checks",
  "Priority review",
];
const palette = [
  "#a4afbd",
  "#579eff",
  "#cb85ff",
  "#5bdb9f",
  "#ffdd67",
  "#ff983a",
  "#ff5067",
];
async function load(signal) {
  const r = await fetch("/api/atlas", { signal });
  if (!r.ok) throw Error();
  const buf = await r.arrayBuffer();
  if (!buf.byteLength || buf.byteLength % 16) throw Error();
  const ints = new Uint32Array(buf),
    floats = new Float32Array(buf);
  const n = buf.byteLength / 16,
    dirs = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const lon = (floats[4 * i + 1] * Math.PI) / 180,
      lat = (floats[4 * i + 2] * Math.PI) / 180;
    dirs[i * 3] = -Math.sin(lon) * Math.cos(lat);
    dirs[i * 3 + 1] = Math.sin(lat);
    dirs[i * 3 + 2] = -Math.cos(lon) * Math.cos(lat);
  }
  return { ints, floats, n, dirs };
}
export function useLayer(tick) {
  const [active, set] = useState(location.hash === "#map/coverage"),
    [atlas, save] = useState(null),
    [updates, mark] = useState({}),
    [failed, error] = useState(false),
    [filter, show] = useState(-1),
    [prior, mode] = useState(false);
  useEffect(() => {
    if (!active) return;
    const ctrl = new AbortController();
    Promise.all([atlas || load(ctrl.signal), get("/api/marks", ctrl.signal)])
      .then(([initial, delta]) => {
        save(initial);
        mark(delta);
        error(false);
      })
      .catch(() => {
        if (!ctrl.signal.aborted) error(true);
      });
    return () => ctrl.abort();
  }, [active, tick]);
  return { active, set, atlas, updates, failed, filter, show, prior, mode };
}
export function Legend({ layer, toggle }) {
  const { active, atlas, failed, filter, show, prior, mode } = layer;
  return (
    <div className="layerPanel">
      <button className="layerSwitch" aria-pressed={active} onClick={toggle}>
        <Layers3 size={16} /> Search coverage <i />
      </button>
      {active && (
        <>
          {failed ? (
            <p role="alert">Layer unavailable. Retrying…</p>
          ) : !atlas ? (
            <p>Loading catalogue…</p>
          ) : (
            <>
              <div className="viewSwitch">
                {["Survey status", "DR25 only"].map((v, i) => (
                  <button
                    key={v}
                    aria-pressed={prior === !!i}
                    onClick={() => {
                      mode(!!i);
                      show(-1);
                    }}
                  >
                    {v}
                  </button>
                ))}
              </div>
              <div className="colorKey">
                {labels.slice(0, prior ? 4 : 7).map((label, i) => (
                  <button
                    key={label}
                    aria-pressed={filter === i}
                    onClick={() => show(filter === i ? -1 : i)}
                  >
                    <i style={{ background: palette[i] }} />
                    {label}
                  </button>
                ))}
              </div>
              <small>
                {fmt(atlas.n)} stars · select a color to isolate it. Zoom in and
                tap a point for its profile.
              </small>
            </>
          )}
        </>
      )}
    </div>
  );
}
export function drawSurvey(c, cam, w, h, layer, fov, hits) {
  const { atlas, updates, filter, prior } = layer;
  if (!atlas) return;
  const m = new Matrix4().multiplyMatrices(
    cam.projectionMatrix,
    cam.matrixWorldInverse,
  ).elements;
  const { ints, floats, n, dirs } = atlas;
  const size = Math.max(1, Math.min(4, 0.95 / Math.sqrt(fov)));
  const groups = palette.map(() => []);
  for (let i = 0; i < n; i++) {
    const x = dirs[i * 3],
      y = dirs[i * 3 + 1],
      z = dirs[i * 3 + 2];
    const depth = m[3] * x + m[7] * y + m[11] * z;
    if (depth <= 0) continue;
    const a = (m[0] * x + m[4] * y + m[8] * z) / depth,
      b = (m[1] * x + m[5] * y + m[9] * z) / depth;
    if (Math.abs(a) > 1 || Math.abs(b) > 1) continue;
    const j = i * 4,
      id = ints[j],
      idx = prior ? ints[j + 3] : (updates[id] ?? ints[j + 3]);
    if (filter >= 0 && idx !== filter) continue;
    const px = (1 + a) * w * 0.5,
      py = (1 - b) * h * 0.5;
    groups[idx].push(px, py);
    if (fov <= 3 || idx >= 4 || filter >= 0)
      hits.current.push({
        x: px,
        y: py,
        kic: id,
        ra: floats[j + 1],
        dec: floats[j + 2],
        label: labels[idx],
      });
  }
  for (const [i, batch] of groups.entries()) {
    c.fillStyle = palette[i];
    c.globalAlpha = fov > 3 && i < 4 ? 0.68 : 1;
    const r = i >= 5 ? 4 : i === 4 ? Math.max(1.9, size) : size;
    for (let j = 0; j < batch.length; j += 2) {
      const x = batch[j],
        y = batch[j + 1];
      if (r < 2) c.fillRect(Math.round(x), Math.round(y), r, r);
      else {
        c.beginPath();
        c.arc(x, y, r, 0, 2 * Math.PI);
        c.fill();
      }
    }
  }
  c.globalAlpha = 1;
}
