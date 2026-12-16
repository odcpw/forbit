// A schematic, edge-on circular orbit. Distances use the primary star's radius.
// The art suggests surface texture. The calculation uses uniform luminous discs.
const models = {
  planet: { days: 2, distance: 3.8, radius: 0.08, intensity: 0,
    answer: "One dip every two days. One orbit every two days." },
  binary: { days: 4, distance: 6.9, radius: 0.56, intensity: 0.38,
    answer: "The stars take turns eclipsing each other. One dip every two days, one orbit every four." },
};

const get = id => document.getElementById(id);
const time = get("time");
const play = get("play");
const companion = get("companion");
const cursor = get("cursor");
const pair = document.querySelector(".pair");
let model, maxLoss, frame, last;

// Area of overlap as a fraction of the primary disc. The smaller disc has radius r.
function overlap(d, r) {
  if (d >= 1 + r) return 0;
  if (d <= 1 - r) return r * r;
  const a = (1 - r * r + d * d) / (2 * d);
  const b = (d - a) / r;
  return (Math.acos(a) + r * r * Math.acos(b) - d * Math.sqrt(1 - a * a)) / Math.PI;
}

function scene(day) {
  const { days, distance, radius, intensity } = model;
  const angle = (day - 3) * 2 * Math.PI / days;
  const x = distance * Math.sin(angle);
  const front = Math.cos(angle) >= 0;
  const loss = overlap(Math.abs(x), radius) * (front ? 1 : intensity)
             / (1 + radius * radius * intensity);
  return { x, front, loss };
}

function height(loss) {
  return 18 + 57 * loss / maxLoss;
}

function render() {
  const day = time.valueAsNumber;
  const { x, front, loss } = scene(day);
  const binary = model === models.binary;
  // Pan and zoom the illustration to keep a luminous companion in view.
  pair.style.transform = binary
    ? `scale(${Math.min(1, 1.39 / (1 + Math.abs(x) / 2))}) translateX(${-25 * x}%)` : "";
  companion.style.left = `${50 + x * 50}%`;
  companion.style.zIndex = front ? 1 : -1;
  companion.hidden = !binary && (!front || Math.abs(x) > 1 + model.radius);
  cursor.style.left = `${100 * day / 6}%`;
  cursor.style.setProperty("--dip", `${height(loss)}%`);
  const brightness = ((1 - loss) * 100).toFixed(1);
  get("reading").textContent = `Day ${day.toFixed(2)} · ${brightness}%`;
  time.setAttribute("aria-valuetext", `Day ${day.toFixed(2)}, brightness ${brightness} percent`);
}

function select(name) {
  model = models[name];
  maxLoss = scene(3).loss;
  for (const id of Object.keys(models)) get(id).setAttribute("aria-pressed", id === name);
  get("answer").textContent = model.answer;
  companion.classList.toggle("star", name === "binary");
  companion.style.width = `${100 * model.radius}%`;
  let path = "";
  for (let i = 0; i <= 2400; i++) {
    path += `${i ? "L" : "M"}${i / 2} ${height(scene(i / 400).loss).toFixed(2)}`;
  }
  get("curve").setAttribute("d", path);
  render();
}

function stop() {
  cancelAnimationFrame(frame);
  frame = null;
  play.setAttribute("aria-label", "Play illustration");
}

function tick(now) {
  // Keep sub-step progress even on high refresh displays.
  const day = (now - last) / 3500;
  time.value = day % 6;
  render();
  frame = requestAnimationFrame(tick);
}

play.addEventListener("click", () => {
  if (frame != null) return stop();
  last = performance.now() - time.valueAsNumber * 3500;
  play.setAttribute("aria-label", "Pause illustration");
  frame = requestAnimationFrame(tick);
});
document.addEventListener("visibilitychange", stop);
time.addEventListener("input", () => { stop(); render(); });
for (const name of Object.keys(models)) {
  get(name).addEventListener("click", () => select(name));
}
select("planet");
document.querySelector(".controls").hidden = false;
document.querySelector("figure").hidden = false;
