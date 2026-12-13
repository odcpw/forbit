import React, { useRef, useEffect, useState } from "react";
import * as T from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { Pause, Play, Maximize, Minimize } from "lucide-react";

function render(host, paused) {
  const renderer = new T.WebGLRenderer({
    alpha: true,
    antialias: true,
    powerPreference: "low-power",
  });
  host.append(renderer.domElement);
  const scene = new T.Scene(),
    camera = new T.OrthographicCamera(-2, 2, 1, -1, 0.05, 16);
  camera.position.set(0, 0, 6);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enablePan = false;
  controls.enableZoom = false;
  controls.enableDamping = true;
  controls.rotateSpeed = 0.34;
  controls.minPolarAngle = 0.5;
  controls.maxPolarAngle = 2.6;
  const texture = new T.TextureLoader().load(
    "/atmosphere.png",
    () => (dirty = true),
  );
  texture.wrapS = T.RepeatWrapping;
  const sphere = new T.SphereGeometry(1, 128, 96);
  const planet = new T.Mesh(
    sphere,
    new T.ShaderMaterial({
      uniforms: { tex: { value: texture } },
      vertexShader: `varying vec3 n;varying vec2 v;void main(){v=uv;n=normalMatrix*normal;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}`,
      fragmentShader: `uniform sampler2D tex;varying vec2 v;varying vec3 n;
 void main(){
 vec3 N=normalize(n);float L=dot(N,normalize(vec3(-.87,.6,-.09)));
 float edge=pow(1.-max(0.,N.z),3.);
 vec3 a=texture2D(tex,v).rgb;
 vec3 b=vec3(.01,.18,.23)*a.g+vec3(.37,.84,.93)*pow(a.g,3.2)+vec3(.5,.30,.12)*a.r;
 vec3 col=b*(.008+pow(max(0.,L),1.65)*1.43)+vec3(.001,.009,.013);
 col+=vec3(.22,.95,1.)*(.002+max(0.,L))*(.58*edge+1.25*pow(edge,3.));
 col+=vec3(.26,.15,.1)*pow(max(0.,L),12.);
 gl_FragColor=vec4(col,1.);}`,
    }),
  );
  planet.rotation.z = 0.36;
  planet.rotation.y = -0.52;
  scene.add(planet);
  const orbit = new T.Group();
  orbit.rotation.z = 0.24;
  scene.add(orbit);
  const at = (a) =>
    new T.Vector3(1.57 * Math.cos(a), -0.255 * Math.sin(a), 1.54 * Math.sin(a));
  const path = new T.LineLoop(
    new T.BufferGeometry().setFromPoints(
      Array.from({ length: 384 }, (_, i) => at((i * Math.PI) / 192)),
    ),
    new T.LineBasicMaterial({
      color: 0xffdeb1,
      transparent: true,
      opacity: 0.83,
    }),
  );
  orbit.add(path);
  const marker = new T.Mesh(
    new T.SphereGeometry(0.017, 24, 16),
    new T.MeshBasicMaterial({ color: 0xfff5db }),
  );
  orbit.add(marker);
  function glow(size, stops) {
    const c = document.createElement("canvas");
    c.width = c.height = 256;
    const ctx = c.getContext("2d");
    const grad = ctx.createRadialGradient(128, 128, 0, 128, 128, 128);
    for (const [r, color] of stops) grad.addColorStop(r, color);
    ctx.fillStyle = grad;
    ctx.fillRect(0, 0, 256, 256);
    const obj = new T.Sprite(
      new T.SpriteMaterial({
        map: new T.CanvasTexture(c),
        transparent: true,
        depthWrite: false,
        blending: T.AdditiveBlending,
      }),
    );
    obj.scale.set(size, size, 1);
    return obj;
  }
  const flare = glow(0.18, [
    [0, "white"],
    [0.13, "#ffc288"],
    [0.44, "#ff7f2840"],
    [1, "#ff962400"],
  ]);
  marker.add(flare);
  const sun = glow(1.83, [
    [0, "white"],
    [0.038, "#fffde5"],
    [0.094, "#ffc477eb"],
    [0.25, "#ef923565"],
    [0.56, "#df792524"],
    [1, "#c5633300"],
  ]);
  sun.position.set(-0.831, 0.54, -1.7);
  scene.add(sun);
  const rayBase = glow(1, [
    [0, "#ffedc1"],
    [0.17, "#ffc47790"],
    [1, "#ffbc4400"],
  ]);
  const rayTex = rayBase.material.map;
  for (let i = 0; i < 7; i++) {
    let ray =
      i === 0
        ? rayBase
        : new T.Sprite(
            new T.SpriteMaterial({
              map: rayTex,
              transparent: true,
              blending: T.AdditiveBlending,
              depthWrite: false,
            }),
          );
    ray.scale.set(0.41 + 0.21 * Math.cos(i * 13.7), 0.009 + 0.009 * (i % 2), 1);
    ray.material.opacity = 0.58;
    ray.material.rotation = (i * Math.PI) / 7;
    sun.add(ray);
  }
  const air = glow(2.46, [
    [0, "#00000000"],
    [0.76, "#29eaff80"],
    [0.811, "#50f3ffa1"],
    [0.855, "#169ebe2a"],
    [1, "#29baff00"],
  ]);
  air.position.set(-0.025, 0.025, -1.4);
  scene.add(air);
  let dirty = true,
    visible = true,
    last = 0,
    elapsed = 0;
  const resize = new ResizeObserver(() => {
    const w = host.clientWidth,
      h = host.clientHeight;
    if (!w || !h) return;
    const r = host.closest(".expanded")
      ? Math.min(w / 3.4, h * 0.42)
      : Math.min(w / 3.36, h * 0.608);
    Object.assign(camera, {
      left: -w / (2 * r),
      right: w / (2 * r),
      top: h / (2 * r) + (host.closest(".expanded") ? 0 : 0.24),
      bottom: -h / (2 * r) + (host.closest(".expanded") ? 0 : 0.24),
    });
    camera.updateProjectionMatrix();
    renderer.setPixelRatio(Math.min(devicePixelRatio, 1.75));
    renderer.setSize(w, h);
    dirty = true;
  });
  resize.observe(host);
  const watch = new IntersectionObserver(
    (entries) => (visible = entries[0].isIntersecting),
  );
  watch.observe(host);
  controls.addEventListener("change", () => (dirty = true));
  renderer.setAnimationLoop((now) => {
    if (!visible || document.hidden || now - last < 32) return;
    const dt = Math.min(0.06, (now - last) / 1000);
    last = now;
    controls.update();
    if (paused.current && !dirty) return;
    if (!paused.current) {
      elapsed += dt;
      planet.rotation.y += dt * 0.023;
    }
    marker.position.copy(at(0.63 + elapsed * 0.075));
    renderer.render(scene, camera);
    dirty = false;
  });
  return () => {
    resize.disconnect();
    watch.disconnect();
    renderer.setAnimationLoop(null);
    controls.dispose();
    scene.traverse((o) => {
      o.geometry?.dispose();
      o.material?.map?.dispose();
      o.material?.dispose();
    });
    texture.dispose();
    renderer.dispose();
    renderer.domElement.remove();
  };
}

export default function Planet() {
  const host = useRef(),
    paused = useRef(matchMedia("(prefers-reduced-motion: reduce)").matches);
  const [stop, setStop] = useState(paused.current),
    [large, setLarge] = useState(false),
    [fallback, setFallback] = useState(false);
  useEffect(() => {
    try {
      return render(host.current, paused);
    } catch {
      setFallback(true);
    }
  }, []);
  useEffect(() => {
    const esc = (e) => {
      if (e.key === "Escape") setLarge(false);
    };
    window.addEventListener("keydown", esc);
    return () => window.removeEventListener("keydown", esc);
  }, []);
  return (
    <div className={"planet " + (large ? "expanded" : "")}>
      <div className="globe" ref={host}>
        {fallback && <div className="staticPlanet" />}
      </div>
      <div className="artControls">
        <div>
          {!fallback && (
            <button
              className="circle"
              aria-label={stop ? "Play orbit" : "Pause orbit"}
              onClick={() => {
                paused.current = !stop;
                setStop(!stop);
              }}
            >
              {stop ? <Play /> : <Pause />}
            </button>
          )}
          <button
            className="circle"
            aria-label={large ? "Collapse illustration" : "Expand illustration"}
            onClick={() => setLarge(!large)}
          >
            {large ? <Minimize /> : <Maximize />}
          </button>
        </div>
        Orbital illustration
      </div>
    </div>
  );
}
