import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import createOrbitSim from "./orbit_sim.js";

const R_EARTH = 6.378137e6;
const R_LEO = R_EARTH + 500.0e3;
const R_GEO = 42.16417e6;
const AU = 1.495978707e11;

const SCENARIO_META = [
  { badge: "SCENARIO 01 · LEO + HOHMANN", altLabel: "SAT ALTITUDE", speedLabel: "SAT SPEED", baseDt: 4.0, baseWarp: 240 },
  { badge: "SCENARIO 02 · EARTH-MOON", altLabel: "MOON DISTANCE", speedLabel: "MOON SPEED", baseDt: 600.0, baseWarp: 18000 },
  { badge: "SCENARIO 03 · INNER SOLAR", altLabel: "EARTH-SUN DIST", speedLabel: "EARTH SPEED", baseDt: 3600.0, baseWarp: 250000 }
];

const INTEGRATOR_NAMES = [
  "YOSHIDA 4 (SYMPLECTIC)",
  "VELOCITY VERLET (SYMPLECTIC)",
  "RK4 (NON-SYMPLECTIC)"
];

const ui = {
  host: document.getElementById("canvas-host"),
  labels: document.getElementById("labels-layer"),
  loading: document.getElementById("loading-overlay"),
  scenarioBadge: document.getElementById("scenario-badge"),
  integratorBadge: document.getElementById("integrator-badge"),
  motionNotice: document.getElementById("motion-notice"),
  altLabel: document.getElementById("alt-label"),
  speedLabel: document.getElementById("speed-label"),
  valAlt: document.getElementById("val-alt"),
  valSpeed: document.getElementById("val-speed"),
  valDe: document.getElementById("val-de"),
  valDl: document.getElementById("val-dl"),
  valTime: document.getElementById("val-time"),
  valPhase: document.getElementById("val-phase"),
  btnHohmann: document.getElementById("btn-hohmann"),
  hohmannInfo: document.getElementById("hohmann-info"),
  maneuverBlock: document.getElementById("maneuver-block"),
  btnPause: document.getElementById("btn-pause"),
  btnReset: document.getElementById("btn-reset"),
  speedSlider: document.getElementById("speed-slider"),
  speedValue: document.getElementById("speed-value")
};

let wasm = null;
let posPtr = 0;
let currentScenario = 0;
let currentIntegrator = 0;
let paused = false;
let warpMultiplier = 1.0;

const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(44, 1, 0.1, 400);
camera.position.set(0, 12.5, 14.5);

const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
const mobileViewer = window.matchMedia("(max-width: 720px), (pointer: coarse)").matches;
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, mobileViewer ? 1 : 2));
renderer.setClearColor(0x002fa7, 0);
ui.host.appendChild(renderer.domElement);

const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.dampingFactor = 0.06;
controls.minDistance = 3.5;
controls.maxDistance = 60;

const ambient = new THREE.AmbientLight(0xffffff, 0.85);
scene.add(ambient);
const keyLight = new THREE.DirectionalLight(0xffffff, 0.9);
keyLight.position.set(12, 18, 10);
scene.add(keyLight);

const worldGroup = new THREE.Group();
scene.add(worldGroup);

let bodyMeshes = [];
let bodyTrails = [];
let bodyTags = [];

function createRing(radius, color, opacity, segments = 128) {
  const pts = [];
  for (let i = 0; i <= segments; i++) {
    const a = (i / segments) * Math.PI * 2;
    pts.push(new THREE.Vector3(Math.cos(a) * radius, 0, -Math.sin(a) * radius));
  }
  const geo = new THREE.BufferGeometry().setFromPoints(pts);
  const mat = new THREE.LineBasicMaterial({ color, transparent: true, opacity });
  return new THREE.Line(geo, mat);
}

function createBlueprintGlobe(radius, fillHex, wireOpacity = 0.55) {
  const group = new THREE.Group();
  const sphere = new THREE.Mesh(
    new THREE.SphereGeometry(radius, 28, 18),
    new THREE.MeshLambertMaterial({ color: fillHex })
  );
  group.add(sphere);

  const wire = new THREE.LineSegments(
    new THREE.WireframeGeometry(new THREE.SphereGeometry(radius * 1.008, 18, 12)),
    new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: wireOpacity })
  );
  group.add(wire);

  group.add(createRing(radius * 1.03, 0xffffff, 0.65, 72));
  return group;
}

function createPolarBlueprintGrid(maxRadius) {
  const group = new THREE.Group();
  const rings = 4;
  for (let i = 1; i <= rings; i++) {
    group.add(createRing((maxRadius * i) / rings, 0xffffff, 0.12, 96));
  }
  const axisMat = new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.14 });
  const xPts = [new THREE.Vector3(-maxRadius, 0, 0), new THREE.Vector3(maxRadius, 0, 0)];
  const zPts = [new THREE.Vector3(0, 0, -maxRadius), new THREE.Vector3(0, 0, maxRadius)];
  group.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(xPts), axisMat));
  group.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(zPts), axisMat));
  return group;
}

function makeTrail(color, maxPoints = 480) {
  const positions = new Float32Array(maxPoints * 3);
  const geo = new THREE.BufferGeometry();
  geo.setAttribute("position", new THREE.BufferAttribute(positions, 3));
  geo.setDrawRange(0, 0);
  const mat = new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.92 });
  const line = new THREE.Line(geo, mat);
  return { line, positions, count: 0, maxPoints };
}

function pushTrailPoint(trail, v) {
  const positions = trail.positions;
  const maxPoints = trail.maxPoints;
  if (trail.count < maxPoints) {
    const o = trail.count * 3;
    positions[o] = v.x;
    positions[o + 1] = v.y;
    positions[o + 2] = v.z;
    trail.count++;
  } else {
    positions.copyWithin(0, 3);
    const o = (maxPoints - 1) * 3;
    positions[o] = v.x;
    positions[o + 1] = v.y;
    positions[o + 2] = v.z;
  }
  trail.line.geometry.attributes.position.needsUpdate = true;
  trail.line.geometry.setDrawRange(0, trail.count);
}

function mapPositionToScene(scenario, idx, px, py, pz, earthPos) {
  if (scenario === 0) {
    const dx = px - earthPos[0];
    const dy = py - earthPos[1];
    const dz = pz - earthPos[2];
    if (idx === 0) return new THREE.Vector3(0, 0, 0);
    const r = Math.hypot(dx, dy, dz);
    if (r < 1) return new THREE.Vector3(0, 0, 0);
    if (idx === 1) {
      const s = 9.4 / r;
      return new THREE.Vector3(dx * s, dz * s, -dy * s);
    }
    const alt = Math.max(0, r - R_EARTH);
    const rVis = 1.15 + 0.5 + 4.55 * Math.pow((alt - 500e3 > 0 ? alt - 500e3 : 0) / (R_GEO - R_LEO), 0.72);
    const clampedR = alt < 500e3 ? 1.15 + 0.5 * (alt / 500e3) : rVis;
    const s = clampedR / r;
    return new THREE.Vector3(dx * s, dz * s, -dy * s);
  }
  if (scenario === 1) {
    const scale = 7.5 / 3.844e8;
    return new THREE.Vector3(px * scale, pz * scale, -py * scale);
  }
  const scale = 5.0 / AU;
  return new THREE.Vector3(px * scale, pz * scale, -py * scale);
}

function createTag(text, accent = false) {
  const el = document.createElement("div");
  el.className = accent ? "body-tag accent" : "body-tag";
  el.textContent = text;
  ui.labels.appendChild(el);
  return el;
}

function clearWorld() {
  while (worldGroup.children.length > 0) {
    worldGroup.remove(worldGroup.children[0]);
  }
  ui.labels.innerHTML = "";
  bodyMeshes = [];
  bodyTrails = [];
  bodyTags = [];
}

function buildScenarioScene(scenario) {
  clearWorld();

  if (scenario === 0) {
    worldGroup.add(createPolarBlueprintGrid(10.0));
    worldGroup.add(createRing(1.65, 0xffffff, 0.45, 96));
    worldGroup.add(createRing(6.20, 0xffffff, 0.55, 128));
    worldGroup.add(createRing(9.40, 0xffffff, 0.22, 128));

    const earth = createBlueprintGlobe(1.15, 0x001f75, 0.5);
    const moon = createBlueprintGlobe(0.32, 0x163da8, 0.6);
    const sat = new THREE.Mesh(
      new THREE.SphereGeometry(0.14, 16, 12),
      new THREE.MeshBasicMaterial({ color: 0xffe17d })
    );

    worldGroup.add(earth, moon, sat);
    bodyMeshes = [earth, moon, sat];

    const moonTrail = makeTrail(0xffffff, 220);
    const satTrail = makeTrail(0xffe17d, 640);
    worldGroup.add(moonTrail.line, satTrail.line);
    bodyTrails = [null, moonTrail, satTrail];

    bodyTags = [
      createTag("EARTH"),
      createTag("MOON"),
      createTag("SAT · LEO", true)
    ];

    camera.position.set(0, 12.2, 13.8);
    controls.target.set(0, 0, 0);
  } else if (scenario === 1) {
    worldGroup.add(createPolarBlueprintGrid(9.0));
    const earth = createBlueprintGlobe(0.85, 0x001f75, 0.55);
    const moon = createBlueprintGlobe(0.32, 0xffe17d, 0.4);
    worldGroup.add(earth, moon);
    bodyMeshes = [earth, moon];

    const moonTrail = makeTrail(0xffe17d, 500);
    worldGroup.add(moonTrail.line);
    bodyTrails = [null, moonTrail];

    bodyTags = [createTag("EARTH"), createTag("MOON", true)];
    camera.position.set(0, 11.5, 12.5);
    controls.target.set(0, 0, 0);
  } else {
    worldGroup.add(createPolarBlueprintGrid(9.5));
    const specs = [
      { name: "SUN", r: 0.52, color: 0xffe17d, trail: null, accent: true },
      { name: "MERCURY", r: 0.12, color: 0xffffff, trail: 0xffffff, accent: false },
      { name: "VENUS", r: 0.16, color: 0xffffff, trail: 0xffffff, accent: false },
      { name: "EARTH", r: 0.18, color: 0xffe17d, trail: 0xffe17d, accent: true },
      { name: "MARS", r: 0.14, color: 0xffffff, trail: 0xffffff, accent: false }
    ];
    for (const s of specs) {
      const mesh = new THREE.Mesh(
        new THREE.SphereGeometry(s.r, 18, 12),
        new THREE.MeshBasicMaterial({ color: s.color })
      );
      worldGroup.add(mesh);
      bodyMeshes.push(mesh);
      if (s.trail !== null) {
        const tr = makeTrail(s.trail, 420);
        worldGroup.add(tr.line);
        bodyTrails.push(tr);
      } else {
        bodyTrails.push(null);
      }
      bodyTags.push(createTag(s.name, s.accent));
    }
    camera.position.set(0, 13.0, 14.0);
    controls.target.set(0, 0, 0);
  }
  controls.update();
}

function getBodyPosMeters(idx) {
  wasm._sim_get_body_pos(idx, posPtr);
  const base = posPtr >> 3;
  return [wasm.HEAPF64[base], wasm.HEAPF64[base + 1], wasm.HEAPF64[base + 2]];
}

function syncSceneFromWasm(recordTrail) {
  const count = wasm._sim_body_count();
  const earthPos = getBodyPosMeters(0);
  const rect = ui.host.getBoundingClientRect();

  for (let i = 0; i < count && i < bodyMeshes.length; i++) {
    const p = getBodyPosMeters(i);
    const v = mapPositionToScene(currentScenario, i, p[0], p[1], p[2], earthPos);
    bodyMeshes[i].position.copy(v);
    if (recordTrail && bodyTrails[i]) {
      pushTrailPoint(bodyTrails[i], v);
    }

    if (bodyTags[i]) {
      const proj = v.clone().project(camera);
      const visible = proj.z >= -1 && proj.z <= 1;
      bodyTags[i].style.display = visible ? "block" : "none";
      if (visible) {
        const sx = (proj.x * 0.5 + 0.5) * rect.width;
        const sy = (-proj.y * 0.5 + 0.5) * rect.height;
        bodyTags[i].style.left = sx.toFixed(1) + "px";
        bodyTags[i].style.top = sy.toFixed(1) + "px";
      }
    }
  }
}

function formatTime(sec) {
  if (sec >= 86400 * 2) {
    return (sec / 86400).toFixed(2) + " d";
  }
  const h = Math.floor(sec / 3600);
  const m = Math.floor((sec % 3600) / 60);
  const s = Math.floor(sec % 60);
  return String(h).padStart(2, "0") + ":" + String(m).padStart(2, "0") + ":" + String(s).padStart(2, "0");
}

function formatSignedExp(v) {
  return (v >= 0 ? "+" : "") + v.toExponential(2);
}

function updateTelemetry() {
  const alt = wasm._sim_get_altitude_km();
  const spd = wasm._sim_get_speed_km_s();
  const dE = wasm._sim_get_energy_drift();
  const dL = wasm._sim_get_angmom_drift();
  const t = wasm._sim_get_time();

  if (currentScenario === 2) {
    ui.valAlt.textContent = (alt / 1.4959787e8).toFixed(4) + " AU";
  } else {
    ui.valAlt.textContent = alt.toLocaleString("en-US", { maximumFractionDigits: 1 }) + " km";
  }
  ui.valSpeed.textContent = spd.toFixed(3) + " km/s";
  ui.valDe.textContent = formatSignedExp(dE);
  ui.valDl.textContent = formatSignedExp(dL);
  ui.valTime.textContent = formatTime(t);

  if (currentScenario === 0) {
    const hs = wasm._sim_get_hohmann_state();
    if (hs === 0) {
      ui.valPhase.textContent = "LEO 500 KM";
      ui.btnHohmann.disabled = false;
      ui.btnHohmann.textContent = "TRIGGER LEO -> GEO BURN";
      if (bodyTags[2]) bodyTags[2].textContent = "SAT · LEO";
    } else if (hs === 1) {
      const eta = wasm._sim_get_hohmann_eta_s();
      ui.valPhase.textContent = "TRANSFER (" + formatTime(eta) + ")";
      ui.btnHohmann.disabled = true;
      ui.btnHohmann.textContent = "COASTING TO APOGEE...";
      if (bodyTags[2]) bodyTags[2].textContent = "SAT · TRANSFER";
    } else {
      ui.valPhase.textContent = "GEO 35,786 KM";
      ui.btnHohmann.disabled = true;
      ui.btnHohmann.textContent = "GEO ORBIT ACHIEVED";
      if (bodyTags[2]) bodyTags[2].textContent = "SAT · GEO";
    }
  } else if (currentScenario === 1) {
    ui.valPhase.textContent = "BARYCENTRIC";
  } else {
    ui.valPhase.textContent = "5-BODY N-BODY";
  }
}

function updateWarpFromSlider() {
  const v = Number(ui.speedSlider.value);
  warpMultiplier = Math.pow(2, (v - 50) / 16);
  const displayWarp = Math.round(SCENARIO_META[currentScenario].baseWarp * warpMultiplier);
  ui.speedValue.textContent = displayWarp.toLocaleString("en-US") + "x";
}

function initScenario(scenarioId) {
  currentScenario = scenarioId;
  const meta = SCENARIO_META[scenarioId];
  ui.scenarioBadge.textContent = meta.badge;
  ui.altLabel.textContent = meta.altLabel;
  ui.speedLabel.textContent = meta.speedLabel;
  ui.maneuverBlock.style.display = scenarioId === 0 ? "block" : "none";

  document.querySelectorAll("[data-scenario]").forEach((btn) => {
    btn.classList.toggle("active", Number(btn.dataset.scenario) === scenarioId);
  });

  wasm._sim_init(currentScenario, currentIntegrator);
  buildScenarioScene(currentScenario);
  updateWarpFromSlider();
  syncSceneFromWasm(true);
  updateTelemetry();
}

function setPaused(nextPaused) {
  paused = nextPaused;
  ui.btnPause.textContent = paused ? "PLAY" : "PAUSE";
  ui.btnPause.setAttribute("aria-pressed", String(paused));
}

function resize() {
  const rect = ui.host.getBoundingClientRect();
  if (rect.width < 10 || rect.height < 10) return;
  camera.aspect = rect.width / rect.height;
  camera.updateProjectionMatrix();
  renderer.setSize(rect.width, rect.height, false);
}

let lastFrameTs = performance.now();
let viewerVisible = true;
let animationReady = false;
let animationId = 0;

function scheduleAnimation() {
  if (animationReady && viewerVisible && !document.hidden && !animationId) {
    animationId = requestAnimationFrame(animate);
  }
}

function updateViewerActivity() {
  if (!viewerVisible || document.hidden) {
    if (animationId) cancelAnimationFrame(animationId);
    animationId = 0;
  } else if (!animationId) {
    lastFrameTs = performance.now();
    scheduleAnimation();
  }
}

if ("IntersectionObserver" in window) {
  new IntersectionObserver((entries) => {
    viewerVisible = entries[0].isIntersecting;
    updateViewerActivity();
  }).observe(ui.host);
}
document.addEventListener("visibilitychange", updateViewerActivity);

function animate(now) {
  animationId = 0;
  if (!viewerVisible || document.hidden) return;
  scheduleAnimation();
  const frameDt = Math.min((now - lastFrameTs) / 1000, 0.05);
  lastFrameTs = now;

  if (wasm && !paused) {
    const meta = SCENARIO_META[currentScenario];
    const simDt = frameDt * meta.baseWarp * warpMultiplier;
    const substeps = Math.max(4, Math.min(64, Math.ceil(simDt / meta.baseDt)));
    wasm._sim_step(simDt, substeps);
    syncSceneFromWasm(true);
    updateTelemetry();
  } else if (wasm) {
    syncSceneFromWasm(false);
  }

  controls.update();
  renderer.render(scene, camera);
}

async function boot() {
  try {
    wasm = await createOrbitSim();
    posPtr = wasm._malloc(3 * 8);

    const reducedMotion = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    if (reducedMotion) {
      setPaused(true);
      ui.motionNotice.textContent = "REDUCED MOTION ACTIVE · PRESS PLAY TO RUN";
    }

    initScenario(0);

    // Pre-seed a short initial arc so the trajectory is immediately legible on load
    for (let i = 0; i < 65; i++) {
      wasm._sim_step(35.0, 7);
      syncSceneFromWasm(true);
    }
    // Optional URL param ?hohmann=1 for automated verification / demo preview
    const params = new URLSearchParams(window.location.search);
    if (params.get("hohmann") === "1") {
      wasm._sim_trigger_hohmann();
      for (let i = 0; i < 160; i++) {
        wasm._sim_step(65.0, 12);
        syncSceneFromWasm(true);
      }
    }
    updateTelemetry();

    ui.loading.classList.add("hidden");
    resize();
    animationReady = true;
    scheduleAnimation();
  } catch (err) {
    ui.loading.textContent = "FAILED TO LOAD WASM ENGINE: " + err.message;
  }
}

document.querySelectorAll("[data-scenario]").forEach((btn) => {
  btn.addEventListener("click", () => initScenario(Number(btn.dataset.scenario)));
});

document.querySelectorAll("[data-integrator]").forEach((btn) => {
  btn.addEventListener("click", () => {
    currentIntegrator = Number(btn.dataset.integrator);
    ui.integratorBadge.textContent = "INTEGRATOR: " + INTEGRATOR_NAMES[currentIntegrator];
    document.querySelectorAll("[data-integrator]").forEach((b) => {
      b.classList.toggle("active", Number(b.dataset.integrator) === currentIntegrator);
    });
    if (wasm) wasm._sim_set_integrator(currentIntegrator);
  });
});

ui.btnHohmann.addEventListener("click", () => {
  if (!wasm || currentScenario !== 0) return;
  wasm._sim_trigger_hohmann();
  if (paused) setPaused(false);
  updateTelemetry();
});

ui.btnPause.addEventListener("click", () => setPaused(!paused));
ui.btnReset.addEventListener("click", () => initScenario(currentScenario));
ui.speedSlider.addEventListener("input", updateWarpFromSlider);

window.addEventListener("resize", resize);
window.addEventListener("keydown", (e) => {
  if (e.code === "Space" && e.target.tagName !== "BUTTON" && e.target.tagName !== "INPUT") {
    e.preventDefault();
    setPaused(!paused);
  }
});

boot();
