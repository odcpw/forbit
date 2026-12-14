import * as THREE from "three";

// ICRF, north up, increasing right ascension to the left. Distances are angular.
const rad = Math.PI / 180,
  clamp = (x, a, b) => Math.min(b, Math.max(a, x));
const wrap = (x) => ((x % 360) + 360) % 360;
export const colors = {
  Kepler: "#74dfff",
  ZTF: "#bda0ff",
  Rubin: "#ff9280",
  TESS: "#70edb4",
  K2: "#f5c374",
};
const amber = "#ffbb65";

function panorama(canvas, draw) {
  const gl = canvas.getContext("webgl2", {
    alpha: false,
    antialias: false,
    powerPreference: "low-power",
  });
  if (!gl) return null;
  const renderer = new THREE.WebGLRenderer({ canvas, context: gl });
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  const scene = new THREE.Scene(),
    ortho = new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 2);
  const loader = new THREE.TextureLoader();
  function texture(file) {
    const map = loader.load(file, draw);
    map.wrapS = THREE.RepeatWrapping;
    map.colorSpace = THREE.NoColorSpace;
    return map;
  }
  const uniforms = {
    dust: { value: texture("/galaxy.jpg") },
    sky: { value: texture("/starmap_4k.jpg") },
    rotation: { value: new THREE.Matrix3() },
    extent: { value: new THREE.Vector2() },
  };
  const material = new THREE.ShaderMaterial({
    uniforms,
    vertexShader: `varying vec2 xy;
    void main(){xy=position.xy;gl_Position=vec4(position.xy,0.,1.);}`,
    fragmentShader: `uniform sampler2D dust, sky;
    uniform vec2 extent;
    uniform mat3 rotation;
    varying vec2 xy;
    void main(){
      vec3 d=normalize(rotation*vec3(xy*extent,-1.));
      vec2 uv=vec2(0.5-atan(-d.x,-d.z)/6.2831853,0.5+asin(d.y)/3.14159265);
      vec3 gas=texture2D(dust,uv).rgb;
      vec3 stars=texture2D(sky,uv).rgb;
      float a=clamp((gas.g-.06)*2.4,0.,1.);
      float m=dot(stars,vec3(.28,.55,.17));
      float b=clamp(.7*(gas.r-gas.b)+a*a*.85,0.,1.);
      vec3 clouds=mix(vec3(.07,.20,.38),vec3(.58,.31,.16),b)*pow(a,1.25);
      float detail=smoothstep(.010,.12,extent.y);
      vec3 col=vec3(.010,.024,.050)+clouds*(.45+.55*detail)+
        (stars*vec3(.70,.85,1.13)+vec3(.4,.25,.10)*m*m)*detail;
      col*=1.0-.33*dot(xy,xy);
      gl_FragColor=vec4(col,1.);
    }`,
  });
  const quad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), material);
  quad.frustumCulled = false;
  scene.add(quad);
  return {
    resize(w, h, r) {
      renderer.setSize(Math.round(w * r), Math.round(h * r), false);
    },
    paint(camera) {
      uniforms.rotation.value.setFromMatrix4(camera.matrixWorld);
      const t = Math.tan((camera.fov * rad) / 2);
      uniforms.extent.value.set(t * camera.aspect, t);
      renderer.render(scene, ortho);
    },
    close() {
      quad.geometry.dispose();
      material.dispose();
      uniforms.sky.value.dispose();
      uniforms.dust.value.dispose();
      renderer.dispose();
    },
  };
}

export function startSky(host, data, pick, readout) {
  const [background, overlay] = host.querySelectorAll("canvas");
  const ctx = overlay.getContext("2d");
  const reduced = matchMedia("(prefers-reduced-motion: reduce)");
  let frame = 0,
    closed = false,
    w = 1,
    h = 1,
    ratio = 1,
    transition = null,
    stars = [],
    field = [],
    near = [],
    hits = [];
  let target = null,
    taps = new Map(),
    gesture = null,
    lastTap = null,
    hover = null;
  const camera = new THREE.PerspectiveCamera(24, 1, 0.01, 2);
  const home = () =>
    host.clientWidth < 480
      ? { ra: 288.5, dec: 43.6, fov: 28 }
      : { ra: 291.5, dec: 44.5, fov: 24 };
  const view = home();
  const request = () => {
    if (!frame && !closed) frame = requestAnimationFrame(paint);
  };
  const globe = panorama(background, request);
  const abort = new AbortController();
  fetch(
    import.meta.env.MODE === "showcase" ? "/field.json" : "/api/kepler-field",
    { signal: abort.signal },
  )
    .then((r) => r.json())
    .then((rows) => {
      field = rows;
      request();
    })
    .catch(() => {});
  fetch("/stars.json", { signal: abort.signal })
    .then((r) => r.json())
    .then((a) => {
      stars = a;
      request();
    })
    .catch(() => {});
  const resize = new ResizeObserver(() => {
    const a = overlay.clientWidth,
      b = overlay.clientHeight;
    if (!a || !b) return;
    w = a;
    h = b;
    ratio = Math.min(devicePixelRatio || 1, 2, Math.sqrt(3200000 / (a * b)));
    overlay.width = Math.round(w * ratio);
    overlay.height = Math.round(h * ratio);
    globe?.resize(w, h, ratio);
    request();
  });
  resize.observe(host);
  const v = new THREE.Vector3();
  function project(ra, dec) {
    const a = ra * rad,
      d = dec * rad,
      c = Math.cos(d);
    v.set(-Math.sin(a) * c, Math.sin(d), -Math.cos(a) * c).applyMatrix4(
      camera.matrixWorldInverse,
    );
    if (v.z >= 0) return;
    v.applyMatrix4(camera.projectionMatrix);
    if (Math.abs(v.x) > 1.08 || Math.abs(v.y) > 1.08) return;
    return [(1 + v.x) * 0.5 * w, (1 - v.y) * 0.5 * h];
  }
  function arc(x, y, r, color, width = 1, start = 0, end = 2 * Math.PI) {
    ctx.beginPath();
    ctx.arc(x, y, r, start, end);
    ctx.lineWidth = width;
    ctx.strokeStyle = color;
    ctx.stroke();
  }
  function light(x, y, size, color) {
    const g = ctx.createRadialGradient(x, y, 0, x, y, size * 5);
    g.addColorStop(0, "#ffffff");
    g.addColorStop(0.12, color);
    g.addColorStop(0.3, color + "42");
    g.addColorStop(1, color + "00");
    ctx.fillStyle = g;
    ctx.fillRect(x - size * 5, y - size * 5, size * 10, size * 10);
  }
  function grid() {
    const step =
      [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 15, 30].find(
        (a) => a > view.fov / 6,
      ) || 30;
    const radius = Math.min(
      180,
      (step * 16) / Math.max(0.22, Math.cos(view.dec * rad)),
    );
    ctx.lineWidth = 0.7;
    ctx.strokeStyle = "#a4d9ff2c";
    const u = Math.floor(view.ra / step) * step,
      m = Math.floor(view.dec / step) * step;
    ctx.beginPath();
    for (const vertical of [false, true]) {
      const count = Math.min(
        90,
        Math.ceil((vertical ? radius : step * 10) / step),
      );
      for (let i = -count; i <= count; i++) {
        let line = false;
        for (let j = -60; j <= 60; j++) {
          const a = vertical ? u + i * step : view.ra + (radius * j) / 60;
          const d = vertical ? view.dec + (step * j) / 6 : m + i * step;
          const p = Math.abs(d) <= 90 ? project(a, d) : null;
          if (!p) {
            line = false;
            continue;
          }
          if (line) ctx.lineTo(...p);
          else ctx.moveTo(...p);
          line = true;
        }
      }
    }
    ctx.stroke();
  }
  function point({ row, x, y }, active, occupied) {
    const color = active ? amber : colors[row.source];
    const hot = active || row.uid === hover;
    light(x, y, hot ? 5 : 2.5, color);
    arc(x, y, hot ? 10 : 5, color, 1.15);
    if (hot) {
      arc(x, y, 24, color + "73");
      arc(x, y, 34, color + "42");
      for (let i = 0; i < 4; i++) {
        const angle = (i * Math.PI) / 2;
        arc(x, y, 29, color, 1.6, angle - 0.37, angle + 0.37);
        ctx.beginPath();
        for (const r of [16, 39])
          ctx.lineTo(x + Math.cos(angle) * r, y + Math.sin(angle) * r);
        ctx.stroke();
      }
    }
    if (hot) occupied.push([x - 43, x + 43, y + 5, 51]);
    if (!data.current.labels && !hot) return;
    ctx.font = (hot ? "600 13px" : "500 11px") + " Inter, sans-serif";
    const width = ctx.measureText(row.name).width;
    let tx = x + (hot ? 43 : 10),
      ty = y + (hot ? -14 : -9);
    const controls = Math.abs(y - h * 0.5) < 110;
    if (tx + width > w - (controls ? 83 : 14)) tx = x - width - (hot ? 43 : 10);
    if (hot && (w < 480 || tx < 6)) {
      ty = y - 47;
      tx = clamp(x - width / 2, 8, w - width - (w < 480 ? 68 : 8));
    }
    if (
      !hot &&
      (ty < h * 0.125 ||
        ty > h * 0.82 ||
        tx < 8 ||
        (ty > h - 210 && tx < 295) ||
        (w < 480 && ty < 130 && tx + width > w - 100) ||
        (tx + width > w - 74 && Math.abs(ty - h * 0.5) < 105) ||
        hits.some(
          (p) =>
            p.row !== row &&
            p.x > tx - 6 &&
            p.x < tx + width + 6 &&
            Math.abs(p.y - ty + 4) < 12,
        ) ||
        occupied.some(
          (o) => tx < o[1] && tx + width > o[0] && Math.abs(o[2] - ty) < o[3],
        ))
    )
      return;
    ctx.shadowBlur = 5;
    ctx.shadowColor = "#000";
    ctx.lineWidth = 3;
    ctx.strokeStyle = "#030912bb";
    ctx.strokeText(row.name, tx, ty);
    ctx.fillStyle = hot ? color : "#d8ecff";
    ctx.fillText(row.name, tx, ty);
    ctx.shadowBlur = 0;
    occupied.push([tx - 13, tx + width + 13, ty, 26]);
  }
  function paint(now) {
    frame = 0;
    if (transition) {
      const { from, to, start, duration, arch } = transition;
      const t = clamp((now - start) / duration, 0, 1),
        u = t * t * (3 - 2 * t);
      view.ra = wrap(from.ra + u * (wrap(to.ra - from.ra + 180) - 180));
      view.dec = from.dec + u * (to.dec - from.dec);
      view.fov = clamp(
        Math.exp((1 - u) * Math.log(from.fov) + u * Math.log(to.fov)) +
          arch * Math.sin(u * Math.PI),
        0.12,
        108,
      );
      if (t < 1) request();
      else transition = null;
    }
    camera.aspect = w / h;
    camera.fov = view.fov;
    camera.rotation.set(view.dec * rad, view.ra * rad, 0, "YXZ");
    camera.updateProjectionMatrix();
    camera.updateMatrixWorld(true);
    globe?.paint(camera);
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.clearRect(0, 0, w, h);
    if (data.current.grid) grid();
    if (view.fov < 45 && view.dec > 5 && view.dec < 86) {
      const scale = clamp(7 / view.fov, 0.28, 1);
      ctx.fillStyle = "#d6e9ff";
      for (const [a, b, m] of field) {
        const p = project(a, b);
        if (!p) continue;
        const s = clamp((13 - m) * 0.32 * scale + 0.42, 0.55, 2.5);
        ctx.globalAlpha = clamp(0.5 * s, 0.19, 0.91);
        ctx.fillRect(p[0], p[1], s, s);
      }
      ctx.globalAlpha = 1;
    }
    for (const [a, b, m] of stars) {
      const p = project(a, b);
      if (!p) continue;
      const size = clamp((6.6 - m) * 0.62, 0.45, 5.5);
      light(...p, size, m < 2 ? "#fff2d3" : "#a1c9ff");
    }
    if (view.fov < 3)
      for (const row of near) {
        const p = project(row[0], row[1]);
        if (p) light(...p, clamp((20 - row[2]) * 0.25, 0.45, 2), "#bcd7f9");
      }
    const { points, chosen } = data.current;
    hits = [];
    const occupied = [];
    for (const row of points) {
      const p = project(row.ra, row.dec);
      if (p) hits.push({ row, x: p[0], y: p[1] });
    }
    // Reserve the reticle before placing names, then draw it on top.
    const focus = hits.find((p) => p.row.uid === chosen?.uid);
    if (focus) occupied.push([focus.x - 132, focus.x + 132, focus.y, 61]);
    for (const p of hits) if (p !== focus) point(p, false, occupied);
    if (focus) point(focus, true, occupied);
    readout(view, !!globe);
  }
  function go(to, ms = 500, arch = 0) {
    hover = null;
    if (reduced.matches) {
      transition = null;
      Object.assign(view, to);
    } else
      transition = {
        from: { ...view },
        to,
        start: performance.now(),
        duration: ms,
        arch,
      };
    request();
  }
  function fly(row) {
    target = row;
    near = [];
    const angle =
      Math.abs(wrap(row.ra - view.ra + 180) - 180) +
      Math.abs(row.dec - view.dec);
    go(
      { ra: row.ra, dec: row.dec, fov: row.source === "Kepler" ? 1.8 : 7 },
      clamp(700 + angle * 6, 780, 1700),
      Math.min(55, angle * 0.65),
    );
    if (import.meta.env.MODE !== "showcase" && row.source === "Kepler") {
      fetch("/api/star?kic=" + encodeURIComponent(row.name.slice(4)), {
        signal: abort.signal,
      })
        .then((r) => (r.ok ? r.json() : null))
        .then((d) => {
          if (d && row === target) {
            near = (d.nearby || [])
              .filter((n) => Number.isFinite(n.ra) && Number.isFinite(n.dec))
              .map((n) => [n.ra, n.dec, n.mag]);
            request();
          }
        })
        .catch(() => {});
    }
  }
  function reset() {
    go(home(), 700);
  }
  function zoom(f) {
    go(
      { ...view, fov: clamp((transition?.to.fov || view.fov) * f, 0.12, 108) },
      240,
    );
  }
  function locate(e) {
    const r = overlay.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }
  function closest(x, y, tolerance = 16) {
    let best = null;
    for (const p of hits) {
      const d = Math.hypot(p.x - x, p.y - y);
      if (d < tolerance) {
        tolerance = d;
        best = p.row;
      }
    }
    return best;
  }
  const span = () => {
    const [p, q] = [...taps.values()];
    return {
      x: (p[0] + q[0]) / 2,
      y: (p[1] + q[1]) / 2,
      d: Math.max(5, Math.hypot(p[0] - q[0], p[1] - q[1])),
    };
  };
  function begin(multiple) {
    const [x, y] = taps.values().next().value;
    gesture = {
      ...(taps.size > 1 ? span() : { x, y }),
      from: { ...view },
      moved: multiple,
    };
  }
  function on(event, fn) {
    overlay.addEventListener(event, fn, {
      signal: abort.signal,
      passive: false,
    });
  }
  on("pointerdown", (e) => {
    if (e.button !== 0) return;
    transition = null;
    overlay.setPointerCapture(e.pointerId);
    taps.set(e.pointerId, locate(e));
    begin(taps.size > 1);
  });
  on("pointerleave", () => {
    hover = null;
    request();
  });
  on("pointermove", (e) => {
    const [x, y] = locate(e);
    if (!taps.has(e.pointerId)) {
      const key = closest(x, y)?.uid;
      if (key !== hover) {
        hover = key;
        overlay.style.cursor = key ? "pointer" : "grab";
        request();
      }
      return;
    }
    taps.set(e.pointerId, [x, y]);
    const pt = taps.size > 1 ? span() : { x, y };
    const dx = pt.x - gesture.x,
      dy = pt.y - gesture.y;
    if (!gesture.moved && Math.hypot(dx, dy) < 4) return;
    gesture.moved = true;
    const base = gesture.from;
    const scale = (2 * Math.tan((base.fov * rad) / 2)) / h / rad;
    view.ra = wrap(
      base.ra + (dx * scale) / Math.max(0.09, Math.cos(base.dec * rad)),
    );
    view.dec = clamp(base.dec + dy * scale, -89.7, 89.7);
    if (pt.d && gesture.d)
      view.fov = clamp((base.fov * gesture.d) / pt.d, 0.12, 108);
    request();
  });
  function end(e) {
    if (!taps.delete(e.pointerId)) return;
    if (taps.size) {
      begin(true);
      return;
    }
    if (e.type === "pointerup" && !gesture.moved) {
      const [x, y] = locate(e),
        hit = closest(x, y, e.pointerType === "touch" ? 25 : 16);
      if (hit) pick(hit);
      else if (
        lastTap &&
        performance.now() - lastTap.t < 350 &&
        Math.hypot(x - lastTap.x, y - lastTap.y) < 24
      )
        reset();
      lastTap = { t: performance.now(), x, y };
    }
    gesture = null;
  }
  for (const event of ["pointerup", "pointercancel", "lostpointercapture"])
    on(event, end);
  on("wheel", (e) => {
    e.preventDefault();
    zoom(Math.exp(clamp(e.deltaY * 0.002, -0.65, 0.65)));
  });
  on("keydown", (e) => {
    if (
      [
        "+",
        "=",
        "-",
        "Home",
        "ArrowLeft",
        "ArrowRight",
        "ArrowUp",
        "ArrowDown",
      ].includes(e.key)
    ) {
      e.preventDefault();
      if (e.key === "Home") return reset();
      if (!e.key.startsWith("Arrow")) return zoom(e.key === "-" ? 1.5 : 0.67);
      const step = view.fov / 5;
      go(
        {
          ...view,
          ra: wrap(
            view.ra +
              (e.key === "ArrowLeft"
                ? step
                : e.key === "ArrowRight"
                  ? -step
                  : 0),
          ),
          dec: clamp(
            view.dec +
              (e.key === "ArrowUp" ? step : e.key === "ArrowDown" ? -step : 0),
            -89,
            89,
          ),
        },
        180,
      );
    }
  });
  request();
  return {
    fly,
    zoom,
    reset,
    request,
    close() {
      closed = true;
      abort.abort();
      resize.disconnect();
      cancelAnimationFrame(frame);
      globe?.close();
    },
  };
}
