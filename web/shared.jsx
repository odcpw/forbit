import React from "react";
export async function get(url, signal) {
  const r = await fetch(url, { signal });
  if (!r.ok) throw new Error("Data unavailable");
  return r.json();
}
export const fmt = (n) => Number(n || 0).toLocaleString("en-US");
export const stamp = (s) => s?.slice(0, 19).replace("T", " ");
export function Stamp({ pixels, center }) {
  if (!pixels) return null;
  const flat = pixels.flat().filter((v) => v != null),
    low = Math.min(...flat),
    high = Math.max(...flat);
  const h = pixels.length,
    w = pixels[0].length;
  return (
    <svg
      className="stamp"
      viewBox={"0 0 " + w + " " + h}
      role="img"
      aria-label="Measured telescope pixels"
    >
      {pixels.map((row, y) =>
        row.map((v, x) => {
          let a = Math.sqrt((v - low) / (high - low || 1));
          return (
            <rect
              key={x}
              x={x}
              y={h - 1 - y}
              width="1.01"
              height="1.01"
              fill={
                v == null
                  ? "#0a161e"
                  : "rgb(" + [242 * a, 248 * a, 255 * a].join(",") + ")"
              }
            />
          );
        }),
      )}
      {center && (
        <circle
          cx={center[0] + 0.5}
          cy={h - center[1] - 0.5}
          r=".61"
          fill="none"
          stroke="#faad43"
          strokeWidth=".15"
        />
      )}
    </svg>
  );
}
