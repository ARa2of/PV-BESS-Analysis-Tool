/* PV-BESS web UI logic (vanilla JS, no build step). */

const $ = (id) => document.getElementById(id);

/* API layer: HTTP calls in the local web tool, direct Python calls when the
   page runs in the browser under Pyodide (window.PVBESS_API is injected by
   pyodide-boot.js in the static build). */
async function postJson(url, payload) {
  const response = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
  });
  return response.json();
}

const API = window.PVBESS_API || {
  run: (payload) => postJson("/api/run", payload),
  size: (payload) => postJson("/api/size", payload),
  optimizeArbitrage: (payload) => postJson("/api/optimize-arbitrage", payload),
  pvProfile: (payload) => postJson("/api/pv-profile", payload),
  parseXlsx: (payload) => postJson("/api/parse-xlsx", payload),
  capabilities: { pvgis: true },
};

const state = {
  demand: null,
  pv: null,
  ev: null,
  raw: null,
  rawRows: null,
  rawResolution: null,
  resolution: 30,
  clipped: 0,
  name: "",
};

const TARIFF_PRESETS = {
  // Power NI (Northern Ireland), VAT included, checked November 2026.
  FT: {
    day: 34.15,
    night: 34.15,
    standing: 14.13,
    startWinter: 1,
    endWinter: 1,
    startSummer: 1,
    endSummer: 1,
    arbitrage: false,
  },
  DT: {
    day: 39.65,
    night: 18.95,
    standing: 14.42,
    startWinter: 1,
    endWinter: 8,
    startSummer: 2,
    endSummer: 9,
    arbitrage: true,
  },
};

const UK_CITIES = {
  Belfast: [54.60, -5.93],
  London: [51.51, -0.13],
  Edinburgh: [55.95, -3.19],
  Cardiff: [51.48, -3.18],
  Manchester: [53.48, -2.24],
  Glasgow: [55.86, -4.25],
  Plymouth: [50.38, -4.14],
  Norwich: [52.63, 1.30],
};

/* Dwelling factors used both for estimating the annual demand and for the
   heating share of the profile shape. */
const HOUSE_TYPES = {
  apartment: { label: "Apartment / flat", demand: 0.85, heating: 0.6 },
  terrace: { label: "Terraced", demand: 0.95, heating: 0.85 },
  semi: { label: "Semi-detached", demand: 1.0, heating: 1.0 },
  detached: { label: "Detached", demand: 1.15, heating: 1.25 },
  bungalow: { label: "Bungalow", demand: 1.05, heating: 1.1 },
};

/* ------------------------------------------------------------------ utils */
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const stepsPerDay = () => Math.round((24 * 60) / state.resolution);

/* ------------------------------------------------------------------ data */
function applyPreset(name) {
  const preset = TARIFF_PRESETS[name];
  $("standing").value = preset.standing;
  $("day-rate").value = preset.day;
  $("night-rate").value = preset.night;
  $("low-start").value = preset.startWinter;
  $("low-end").value = preset.endWinter;
  $("low-start-summer").value = preset.startSummer;
  $("low-end-summer").value = preset.endSummer;
}

/* True when hour is inside [start, end), supporting windows over midnight. */
function windowHour(hour, start, end) {
  if (start === end) return false;
  return start < end ? hour >= start && hour < end : hour >= start || hour < end;
}

function parseCsv(text) {
  const rows = [];
  for (const line of text.split(/\r?\n/)) {
    const trimmed = line.trim();
    if (!trimmed) continue;
    const parts = trimmed.split(/[,;\t]/).map((p) => p.trim());
    const nums = parts.map(Number);
    if (nums.some((n) => Number.isNaN(n))) continue; // header or text row
    rows.push(nums);
  }
  return rows;
}

function setRows(rows, name) {
  if (!rows.length) return;
  state.rawRows = rows;
  state.name = name;
  populateMapping(rows);
  renderPreview(rows);
  $("preview").classList.remove("hidden");
  applyMapping();
}

function populateMapping(rows) {
  const nCols = Math.max(...rows.map((r) => r.length));
  for (const [id, allowNone, defaultValue] of [
    ["map-demand", false, 0],
    ["map-pv", true, 1],
    ["map-ev", true, 2],
  ]) {
    const select = $(id);
    select.innerHTML = "";
    if (allowNone) {
      const option = document.createElement("option");
      option.value = "-1";
      option.textContent = "none";
      select.appendChild(option);
    }
    for (let c = 0; c < nCols; c++) {
      const option = document.createElement("option");
      option.value = String(c);
      option.textContent = `Column ${c + 1}`;
      select.appendChild(option);
    }
    select.value = String(Math.min(defaultValue, nCols - 1));
  }
}

function renderPreview(rows) {
  const nCols = Math.max(...rows.map((r) => r.length));
  const head = `<tr><th>#</th>${Array.from({ length: nCols }, (_, c) => `<th>Col ${c + 1}</th>`).join("")}</tr>`;
  const body = rows
    .slice(0, 5)
    .map((row, i) => `<tr><td>${i + 1}</td>${Array.from({ length: nCols }, (_, c) => `<td>${row[c] ?? ""}</td>`).join("")}</tr>`)
    .join("");
  $("preview-table").innerHTML = `<thead>${head}</thead><tbody>${body}</tbody>`;
}

function applyMapping() {
  if (!state.rawRows) return;
  const column = (index) =>
    index >= 0 ? state.rawRows.map((row) => row[index] ?? 0) : state.rawRows.map(() => 0);
  applyProfile(
    column(Number($("map-demand").value)),
    column(Number($("map-pv").value)),
    column(Number($("map-ev").value)),
    null,
    state.name
  );
}

function applyProfile(demand, pv, ev, resolution, name) {
  const d = sanitize(demand);
  const p = sanitize(pv);
  const e = sanitize(ev);
  state.clipped = d.clipped + p.clipped + e.clipped;
  state.raw = { demand: d.values, pv: p.values, ev: e.values };
  state.rawResolution =
    resolution ?? detectResolution(demand.length) ?? Number($("resolution").value);
  state.resolution = state.rawResolution;
  state.name = name;
  $("resolution").value = String(state.resolution);
  resampleTo(state.resolution);
}

/* Power profiles are non-negative in this model: clip small negative values
   (e.g. from metered inverter night consumption) and report how many. */
function sanitize(values) {
  let clipped = 0;
  const out = values.map((v) => {
    if (v < 0) {
      clipped += 1;
      return 0;
    }
    return v;
  });
  return { values: out, clipped };
}

/* Pick the resolution only when a single candidate yields ~365 days. */
function detectResolution(nRows) {
  const matches = [10, 30, 60].filter((res) => {
    const days = (nRows * res) / 60 / 24;
    return Math.abs(days - Math.round(days)) < 1e-9 && days >= 360 && days <= 366;
  });
  return matches.length === 1 ? matches[0] : null;
}

/* Downsample power profiles by averaging whole blocks (energy preserving). */
function resampleTo(resolution) {
  const factor = resolution / state.rawResolution;
  if (!(factor >= 1) || Math.abs(factor - Math.round(factor)) > 1e-9) {
    $("resolution").value = String(state.resolution);
    $("data-status").textContent =
      `Cannot resample from ${state.rawResolution} to ${resolution} minutes ` +
      "(only coarser resolutions in whole multiples are supported).";
    return;
  }
  const step = Math.round(factor);
  const resample = (values) => {
    if (step === 1) return values.slice();
    const usable = Math.floor(values.length / step) * step;
    const out = [];
    for (let i = 0; i < usable; i += step) {
      let sum = 0;
      for (let k = 0; k < step; k++) sum += values[i + k];
      out.push(sum / step);
    }
    return out;
  };
  state.demand = resample(state.raw.demand);
  state.pv = resample(state.raw.pv);
  state.ev = resample(state.raw.ev);
  state.resolution = resolution;
  updateStatus();
}

function energyKwh(values) {
  return values.reduce((a, b) => a + b, 0) * (60 / state.resolution);
}

function updateStatus() {
  if (!state.demand) {
    $("data-status").textContent = "No data loaded yet.";
    $("run").disabled = true;
    return;
  }
  const n = state.demand.length;
  const days = (n * state.resolution) / 60 / 24;
  const perDay = n / days;
  const misfit = Math.abs(perDay - Math.round(perDay)) > 1e-6 || Math.round(perDay) % 24 !== 0;
  $("data-status").textContent =
    `${state.name}: ${n.toLocaleString()} rows ~ ${days.toFixed(0)} days @ ${state.resolution} min` +
    (state.rawResolution && state.resolution !== state.rawResolution
      ? ` (resampled from ${state.rawResolution} min)`
      : "") +
    ` · demand ${energyKwh(state.demand).toFixed(0)} kWh · ` +
    `PV ${energyKwh(state.pv).toFixed(0)} kWh · ` +
    `EV ${energyKwh(state.ev).toFixed(0)} kWh` +
    (misfit ? " · ⚠ the selected resolution does not fit this file" : "") +
    (state.clipped > 0
      ? ` · ${state.clipped} negative values clipped to zero`
      : "");
  $("run").disabled = false;
}

/* --------------------------------------------------------------- generators */
function monthOfDay(doy) {
  const monthDays = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
  let d = doy;
  for (let m = 0; m < 12; m++) {
    if (d <= monthDays[m]) return m + 1;
    d -= monthDays[m];
  }
  return 12;
}

/* Monthly atmospheric clearness for the UK (fraction of clear-sky GHI),
   calibrated so that the annual yield is in the realistic 850-1000 kWh/kWp
   range across the UK. */
const MONTHLY_CLEARNESS = [0.35, 0.41, 0.50, 0.60, 0.66, 0.68, 0.66, 0.63, 0.55, 0.44, 0.35, 0.30];

function generateHousehold({ annualKwh, occupants, heating, seed }) {
  const rng = mulberry32(seed);
  const perDay = stepsPerDay();
  const values = new Array(365 * perDay);
  const seasonalAmplitude =
    heating === "heatpump" ? 0.55 : heating === "resistive" ? 0.45 : 0.28;
  const heatingBoost = heating === "none" ? 0 : 0.3;
  for (let day = 0; day < 365; day++) {
    const doy = day + 1;
    const weekend = day % 7 >= 5 ? 1 : 0;
    const season = 1 + seasonalAmplitude * Math.cos((2 * Math.PI * (doy - 15)) / 365);
    const dailyNoise = 0.8 + 0.4 * rng();
    for (let s = 0; s < perDay; s++) {
      const h = ((s + 0.5) * state.resolution) / 60;
      const morning = Math.exp(-0.5 * ((h - (7.2 + weekend * 0.8)) / 1.1) ** 2);
      const evening = Math.exp(-0.5 * ((h - (19 + weekend * 0.4)) / 1.9) ** 2);
      const midday = weekend * 0.35 * Math.exp(-0.5 * ((h - 13.5) / 2.5) ** 2);
      const morningHeat = heatingBoost * Math.exp(-0.5 * ((h - 6) / 1.5) ** 2);
      const base = 0.12 + 0.04 * occupants;
      values[day * perDay + s] =
        (base + 0.85 * morning + (1.2 + 0.12 * occupants) * evening + midday + morningHeat) *
        season *
        dailyNoise;
    }
  }
  const total = values.reduce((a, b) => a + b, 0) * (state.resolution / 60);
  const scale = annualKwh / total;
  return values.map((v) => v * scale);
}

/* Rough annual electricity estimate when the user does not know it.
   Base + per occupant, scaled by dwelling type, plus electric heating. */
function estimateAnnualDemand({ occupants, houseType, heating }) {
  const type = HOUSE_TYPES[houseType];
  let estimate = (900 + 950 * occupants) * type.demand;
  if (heating === "heatpump") estimate += 2800 * type.heating;
  if (heating === "resistive") estimate += 2200 * type.heating;
  return Math.round(estimate / 10) * 10;
}

function generatePv({ lat, lon, kwp, tilt, azimuth }) {
  const rad = Math.PI / 180;
  const perDay = stepsPerDay();
  const values = new Array(365 * perDay).fill(0);
  const tiltR = tilt * rad;
  const azR = azimuth * rad;
  const latR = lat * rad;
  // Cloudiness increases towards the north of the UK.
  const latitudeFactor = 1 - 0.02 * Math.max(0, lat - 51.5);
  for (let day = 0; day < 365; day++) {
    const doy = day + 1;
    const decl = 23.45 * rad * Math.sin((2 * Math.PI * (284 + doy)) / 365);
    // Day-to-day clearness variability: a single monthly average would never
    // let a clear day reach its real peak.  The factor averages to 1 so the
    // annual yield stays calibrated.
    const noise = Math.sin((day + 1) * 12.9898 + lat * 78.233 + lon * 37.719) * 43758.5453;
    const dayFactor = 0.45 + 1.1 * (noise - Math.floor(noise));
    const kt = Math.min(
      0.98,
      MONTHLY_CLEARNESS[monthOfDay(doy) - 1] * latitudeFactor * dayFactor
    );
    for (let s = 0; s < perDay; s++) {
      const hour = ((s + 0.5) * state.resolution) / 60;
      const solarTime = hour + lon / 15;
      const omega = (solarTime - 12) * 15 * rad;
      const sinAlt =
        Math.sin(latR) * Math.sin(decl) + Math.cos(latR) * Math.cos(decl) * Math.cos(omega);
      if (sinAlt <= 0.03) continue;
      const am = 1 / Math.max(sinAlt, 0.05);
      const dniClear = 1367 * Math.pow(0.7, Math.pow(am, 0.678));
      const ghiClear = 1098 * sinAlt * Math.exp(-0.059 / sinAlt);
      const ghi = kt * ghiClear;
      const dni = kt * dniClear;
      const dhi = Math.max(ghi - dni * sinAlt, 0);
      const cosInc =
        Math.sin(decl) * Math.sin(latR) * Math.cos(tiltR) -
        Math.sin(decl) * Math.cos(latR) * Math.sin(tiltR) * Math.cos(azR) +
        Math.cos(decl) * Math.cos(latR) * Math.cos(tiltR) * Math.cos(omega) +
        Math.cos(decl) * Math.sin(latR) * Math.sin(tiltR) * Math.cos(azR) * Math.cos(omega) +
        Math.cos(decl) * Math.sin(tiltR) * Math.sin(azR) * Math.sin(omega);
      const poa =
        dni * Math.max(cosInc, 0) +
        (dhi * (1 + Math.cos(tiltR))) / 2 +
        (ghi * 0.2 * (1 - Math.cos(tiltR))) / 2;
      values[day * perDay + s] = (poa / 1000) * kwp * 0.8;
    }
  }
  return values;
}

function generateEv({ chargerKw, sessionsPerWeek, energyPerSession, arrivalHour, seed }) {
  const rng = mulberry32(seed);
  const perDay = stepsPerDay();
  const values = new Array(365 * perDay).fill(0);
  const dt = state.resolution / 60;
  const expected = Math.min(sessionsPerWeek / 7, 3);
  for (let day = 0; day < 365; day++) {
    const doy = day + 1;
    // ERM study: residential demand is ~22% higher in December, ~9% lower in summer.
    const season = 1 + 0.16 * Math.cos((2 * Math.PI * (doy - 15)) / 365);
    // The weekend plug-in peak is about an hour earlier than on weekdays.
    const shift = day % 7 >= 5 ? -1 : 0;
    let nSessions = Math.floor(expected);
    if (rng() < expected - nSessions) nSessions += 1;
    for (let k = 0; k < nSessions; k++) {
      const startHour = Math.min(23.5, Math.max(0, arrivalHour + shift + (rng() - 0.5) * 2));
      let remaining = energyPerSession * season;
      let step = day * perDay + Math.floor((startHour / 24) * perDay);
      const lastStep = (day + 1) * perDay;
      while (remaining > 1e-6 && step < lastStep) {
        const power = Math.min(chargerKw, remaining / dt);
        values[step] += power;
        remaining -= power * dt;
        step += 1;
      }
    }
  }
  return values;
}

/* Derive sessions and energy per session from what users actually know.
   Efficiency is a fixed assumption (3.5 mi/kWh) as users rarely know it. */
const EV_EFFICIENCY_MI_PER_KWH = 3.5;

function evDerived() {
  const miles = Number($("gen-ev-miles").value);
  const homeShare = Number($("gen-ev-home").value);
  const battery = Number($("gen-ev-battery").value);
  const weeklyHome = (miles / EV_EFFICIENCY_MI_PER_KWH) * (homeShare / 100);
  const sessionEnergy = Math.min(battery * 0.5, weeklyHome);
  const sessions = sessionEnergy > 0 ? weeklyHome / sessionEnergy : 0;
  return { weeklyHome, sessionEnergy, sessions };
}

function refreshEvSummary() {
  const { weeklyHome, sessionEnergy, sessions } = evDerived();
  $("gen-ev-summary").textContent =
    weeklyHome > 0
      ? `≈ ${weeklyHome.toFixed(1)} kWh/week charged at home (at ${EV_EFFICIENCY_MI_PER_KWH} mi/kWh) → ${sessions.toFixed(1)} sessions/week of ≈ ${sessionEnergy.toFixed(1)} kWh`
      : "Enter a weekly mileage to derive the charging sessions.";
}

function applyGenerated(kind, values) {
  if (!state.raw || state.raw.demand.length !== values.length) {
    state.raw = {
      demand: new Array(values.length).fill(0),
      pv: new Array(values.length).fill(0),
      ev: new Array(values.length).fill(0),
    };
  } else {
    state.raw = { demand: state.demand.slice(), pv: state.pv.slice(), ev: state.ev.slice() };
  }
  state.rawResolution = state.resolution;
  state.raw[kind] = values;
  state.demand = state.raw.demand.slice();
  state.pv = state.raw.pv.slice();
  state.ev = state.raw.ev.slice();
  if (!state.name) state.name = "Generated profiles";
  updateStatus();
}

/* ----------------------------------------------------------------- controls */
$("file").addEventListener("change", async (event) => {
  const file = event.target.files[0];
  if (!file) return;
  try {
    if (file.name.toLowerCase().endsWith(".csv")) {
      setRows(parseCsv(await file.text()), file.name);
    } else {
      const base64 = await new Promise((resolve, reject) => {
        const reader = new FileReader();
        reader.onload = () => resolve(String(reader.result).split(",")[1]);
        reader.onerror = reject;
        reader.readAsDataURL(file);
      });
      const payload = await API.parseXlsx({ content_base64: base64 });
      if (payload.error) throw new Error(payload.error);
      setRows(payload.rows, file.name);
    }
  } catch (error) {
    $("data-status").textContent = `Could not read the file: ${error.message}`;
  }
});

$("load-example").addEventListener("click", () => {
  // Generic average UK household + 3.3 kWp PV (Belfast) + average EV,
  // generated at the currently selected resolution.
  state.raw = null;
  state.clipped = 0;
  state.name = "Typical example";
  applyGenerated(
    "demand",
    generateHousehold({ annualKwh: 2800, occupants: 2, heating: "none", seed: 1 })
  );
  applyGenerated(
    "pv",
    generatePv({ lat: 54.6, lon: -5.93, kwp: 3.3, tilt: 35, azimuth: 0 })
  );
  applyGenerated(
    "ev",
    generateEv({
      chargerKw: 7.4,
      sessionsPerWeek: 1,
      energyPerSession: 25,
      arrivalHour: 18,
      seed: 1,
    })
  );
  $("gen-pv-kwp").value = "3.3";
});

$("resolution").addEventListener("change", (event) => {
  if (!state.raw) {
    state.resolution = Number(event.target.value);
    updateStatus();
    return;
  }
  resampleTo(Number(event.target.value));
});

$("tariff-preset").addEventListener("change", (event) => applyPreset(event.target.value));
$("apply-map").addEventListener("click", applyMapping);
$("help-toggle").addEventListener("click", () => $("help-box").classList.toggle("hidden"));

const VIEWS = ["home", "cba", "sizing", "sources", "sizing-sources"];

function showView(name) {
  for (const view of VIEWS) {
    $(`view-${view}`).classList.toggle("hidden", view !== name);
  }
  // The inputs panel is shared by the two tools: move it to the active one.
  if (name === "cba" || name === "sizing") {
    $(name === "sizing" ? "inputs-host-sizing" : "inputs-host-cba").appendChild(
      $("inputs-panel")
    );
    applyInputVisibility();
  }
  if (name === "sizing" && typeof updateSizingSummary === "function") {
    updateSizingSummary();
  }
  document.querySelectorAll(".nav-tab").forEach((b) => {
    b.classList.toggle(
      "active",
      b.dataset.view === name ||
        (name === "sources" && b.dataset.view === "cba") ||
        (name === "sizing-sources" && b.dataset.view === "sizing")
    );
  });
  document.querySelectorAll(".subtab").forEach((b) => {
    const group = b.closest(".subtabs").dataset.tool;
    const active =
      (name === group && b.dataset.target === group) ||
      (name === "sources" && group === "cba" && b.dataset.target === "sources") ||
      (name === "sizing-sources" &&
        group === "sizing" &&
        b.dataset.target === "sizing-sources");
    b.classList.toggle("active", active);
  });
}

document.querySelectorAll(".nav-tab").forEach((button) => {
  button.addEventListener("click", () => showView(button.dataset.view));
});

document.querySelectorAll("[data-goto]").forEach((button) => {
  button.addEventListener("click", () => showView(button.dataset.goto));
});

document.querySelectorAll(".subtab").forEach((button) => {
  button.addEventListener("click", () => showView(button.dataset.target));
});

const citySelect = $("gen-pv-city");
for (const city of Object.keys(UK_CITIES)) {
  const option = document.createElement("option");
  option.value = city;
  option.textContent = city;
  citySelect.appendChild(option);
}
citySelect.addEventListener("change", () => {
  const [lat, lon] = UK_CITIES[citySelect.value];
  $("gen-pv-lat").value = lat;
  $("gen-pv-lon").value = lon;
});

// PVGIS cannot be called from the browser (CORS), so the option is removed
// when the page runs in the static Pyodide build.
if (API.capabilities && API.capabilities.pvgis === false) {
  const option = document.querySelector('#gen-pv-source option[value="pvgis"]');
  if (option) option.remove();
}

["gen-ev-miles", "gen-ev-home", "gen-ev-battery"].forEach((id) =>
  $(id).addEventListener("change", refreshEvSummary)
);

function refreshEstimateText() {
  const estimate = estimateAnnualDemand({
    occupants: Number($("gen-house-people").value),
    houseType: $("gen-house-type").value,
    heating: $("gen-house-heating").value,
  });
  $("gen-house-estimate-text").textContent = `Estimated ≈ ${estimate.toLocaleString()} kWh/year`;
  // Always keep the annual demand in sync with the household settings.
  $("gen-house-kwh").value = String(estimate);
}

["gen-house-people", "gen-house-type", "gen-house-heating"].forEach((id) =>
  $(id).addEventListener("change", refreshEstimateText)
);

$("gen-house-estimate").addEventListener("click", refreshEstimateText);

document.querySelectorAll("[data-generate]").forEach((button) => {
  button.addEventListener("click", async () => {
    const kind = button.dataset.generate;
    if (kind === "household") {
      const annualKwh = Number($("gen-house-kwh").value);
      if (!(annualKwh > 0)) {
        $("gen-house-estimate-text").textContent =
          "Enter a positive annual demand (or use the estimate).";
        return;
      }
      applyGenerated(
        "demand",
        generateHousehold({
          annualKwh,
          occupants: Number($("gen-house-people").value),
          heating: $("gen-house-heating").value,
          seed: Number($("gen-house-seed").value),
        })
      );
    } else if (kind === "pv") {
      const kwp = Number($("gen-pv-kwp").value);
      const lat = Number($("gen-pv-lat").value);
      const lon = Number($("gen-pv-lon").value);
      const tilt = Number($("gen-pv-tilt").value);
      const azimuth = Number($("gen-pv-azimuth").value);

      if ($("gen-pv-source").value === "pvgis") {
        button.disabled = true;
        button.textContent = "Fetching from PVGIS...";
        try {
          const payload = await API.pvProfile({
            lat, lon, kwp, tilt, azimuth, resolution_min: state.resolution,
          });
          if (payload.error) throw new Error(payload.error);
          applyGenerated("pv", payload.values);
        } catch (error) {
          $("data-status").textContent =
            `PVGIS unavailable (${error.message}) - using the built-in model instead`;
          applyGenerated("pv", generatePv({ lat, lon, kwp, tilt, azimuth }));
        } finally {
          button.disabled = false;
          button.textContent = "Generate & use as PV";
        }
        return;
      }

      applyGenerated("pv", generatePv({ lat, lon, kwp, tilt, azimuth }));
    } else if (kind === "ev") {
      const { sessions, sessionEnergy } = evDerived();
      if (!(sessions > 0)) {
        $("gen-ev-summary").textContent =
          "Enter a weekly mileage to derive the sessions.";
        return;
      }
      applyGenerated(
        "ev",
        generateEv({
          chargerKw: Number($("gen-ev-kw").value),
          sessionsPerWeek: sessions,
          energyPerSession: sessionEnergy,
          arrivalHour: Number($("gen-ev-arrival").value),
          seed: Number($("gen-ev-seed").value),
        })
      );
    }
  });
});

/* ------------------------------------------------------------------- run */
function buildPayload() {
  if (!state.demand) {
    $("run-status").textContent = "Load or generate a profile first.";
    return null;
  }
  const preset = $("tariff-preset").value;
  const dayRate = Number($("day-rate").value);
  const nightRate = Number($("night-rate").value);
  const startWinter = Number($("low-start").value);
  const endWinter = Number($("low-end").value);
  const startSummer = Number($("low-start-summer").value);
  const endSummer = Number($("low-end-summer").value);
  if (!(dayRate >= 0) || !(nightRate >= 0)) {
    $("run-status").textContent = "Enter valid day and night rates.";
    return null;
  }
  // The 24-hour price profile is built from the day/night rates and the
  // winter window; the summer window is applied by the engine per day.
  const prices = Array.from({ length: 24 }, (_, h) =>
    windowHour(h, startWinter, endWinter) ? nightRate : dayRate
  );
  const efficiency = Number($("bess-eff").value) / 100;
  const dod = Number($("bess-dod").value) / 100;
  const bessPrice = Number($("bess-price").value);
  // The model distinguishes a fixed BESS cost component that does not
  // decline with the annual price drop.  Only the total price is known by
  // the user, so the original 15% split (PVBTO.m) is applied internally.
  const BESS_FIXED_SHARE = 0.15;
  if (!(efficiency > 0) || !(dod > 0) || !(bessPrice > 0)) {
    $("run-status").textContent = "Check the BESS inputs (positive values).";
    return null;
  }
  const systemType = document.querySelector('input[name="system"]:checked').value;

  const payload = {
    demand: state.demand,
    pv: state.pv,
    ev: state.ev,
    data_resolution_min: state.resolution,
    pv_size_kwp: systemType === "battery_only" ? 0 : Number($("gen-pv-kwp").value),
    pv_cost_gbp_per_kwp: Number($("pv-cost").value),
    pv_lifetime_years: Number($("pv-lifetime").value),
    system_type: systemType,
    pth_charge: 0,
    pth_discharge: 0,
    charge_fractions: [
      Number($("pcns-winter").value) / 100,
      Number($("pcns-spring").value) / 100,
      Number($("pcns-summer").value) / 100,
      Number($("pcns-autumn").value) / 100,
    ],
    // The web tool always uses the corrected behaviour (the legacy quirks
    // remain available through the Python API for paper reproduction).
    fixed: true,
    multi_year: $("multi-year").checked,
    bess: {
      capacity_kwh: Number($("bess-kwh").value),
      power_kw: Number($("bess-kw").value),
      dod,
      round_trip_efficiency: Math.sqrt(efficiency),
      inverter_efficiency: Math.sqrt(efficiency),
      warranty_years: Number($("bess-lty").value),
      price_gbp_per_kwh: bessPrice * (1 - BESS_FIXED_SHARE),
      fixed_price_gbp_per_kwh: bessPrice * BESS_FIXED_SHARE,
    },
    tariff: {
      name: preset,
      standing_charge_p_per_day: Number($("standing").value),
      export_price_p_per_kwh: Number($("export").value),
      export_limit_kw: Number($("export-limit").value),
      hourly_prices: prices,
      low_tariff_start_hour: startWinter,
      low_tariff_end_hour: endWinter,
      low_tariff_start_hour_summer: startSummer,
      low_tariff_end_hour_summer: endSummer,
      arbitrage_enabled: TARIFF_PRESETS[preset].arbitrage,
    },
    cba: {
      interest_rate: Number($("cba-interest").value) / 100,
      electricity_inflation: Number($("cba-inflation").value) / 100,
      bess_price_decline: Number($("cba-decline").value) / 100,
      installation_year: Number($("cba-year").value),
    },
  };
  return payload;
}

$("run").addEventListener("click", async () => {
  const payload = buildPayload();
  if (!payload) return;
  $("run-status").innerHTML = '<span class="spinner"></span>Running the simulation...';
  $("run").disabled = true;
  try {
    const data = await API.run(payload);
    if (data.error) throw new Error(data.error);
    renderResults(data);
    $("run-status").textContent = "Done.";
  } catch (error) {
    $("run-status").textContent = `Error: ${error.message}`;
  } finally {
    $("run").disabled = false;
  }
});

/* Tune the seasonal night-charge fractions for the maximum BESS NPV. */
$("optimise-pcns").addEventListener("click", async () => {
  const payload = buildPayload();
  if (!payload) return;
  const button = $("optimise-pcns");
  button.disabled = true;
  $("pcns-status").innerHTML = '<span class="spinner"></span>Searching...';
  try {
    const data = await API.optimizeArbitrage(payload);
    if (data.error) throw new Error(data.error);
    const values = data.charge_fractions.map((f) => Math.round(f * 100));
    ["winter", "spring", "summer", "autumn"].forEach((season, i) => {
      $(`pcns-${season}`).value = values[i];
    });
    $("pcns-status").textContent =
      `Optimised: BESS NPV ${money(data.npv)} (was ${money(data.baseline_npv)}), ${data.evaluations} simulations.`;
  } catch (error) {
    $("pcns-status").textContent = `Error: ${error.message}`;
  } finally {
    button.disabled = false;
  }
});

/* ---------------------------------------------------------------- sizing */
const SIZING_MODE_HINTS = {
  both: "Sizes the PV first, then the BESS for each replacement year.",
  pv: "Uses the BESS specifications on the left as they are and finds the best PV size.",
  bess: "Uses the PV size entered in the PV generator tab and finds the best BESS sizes.",
};

function applySizingMode() {
  const mode = $("sizing-mode").value;
  $("sizing-pv-bounds").classList.toggle("hidden", mode === "bess");
  $("sizing-bess-bounds").classList.toggle("hidden", mode === "pv");
  $("sizing-mode-hint").textContent = SIZING_MODE_HINTS[mode];
  applyInputVisibility();
}

/* In the sizing view, hide the fields the optimiser determines. */
function applyInputVisibility() {
  const sizing = !$("view-sizing").classList.contains("hidden");
  const mode = $("sizing-mode").value;
  const sizesBess = sizing && mode !== "pv";
  const sizesPv = sizing && mode !== "bess";
  document
    .querySelectorAll(".bess-size-field")
    .forEach((el) => el.classList.toggle("hidden", sizesBess));
  // In the sizing, the night-charging fractions are an output, not an input.
  document
    .querySelectorAll(".bess-control-field")
    .forEach((el) => el.classList.toggle("hidden", sizesBess));
  // Analysis-only controls (system type, multi-year, run button).
  document
    .querySelectorAll(".analysis-only")
    .forEach((el) => el.classList.toggle("hidden", sizing));
  document
    .querySelectorAll(".pv-size-field")
    .forEach((el) => el.classList.toggle("hidden", sizesPv));
  // Generating PV at a fixed size makes no sense while the PV is being sized.
  $("gen-pv-button").classList.toggle("hidden", sizesPv);
  $("gen-pv-note").classList.toggle("hidden", !sizesPv);
}

$("sizing-mode").addEventListener("change", applySizingMode);

function updateSizingSummary() {
  const parts = [];
  if (state.demand) {
    const days = (state.demand.length * state.resolution) / 60 / 24;
    parts.push(
      `Profile: ${state.demand.length.toLocaleString()} rows ~ ${days.toFixed(0)} days @ ${state.resolution} min`
    );
  } else {
    parts.push("Profile: none loaded (load or generate data in the Analysis tab)");
  }
  const preset = $("tariff-preset").value;
  const label = preset === "FT" ? "Flat" : "Economy 7";
  parts.push(
    `Tariff: ${label} - ${$("day-rate").value} / ${$("night-rate").value} p/kWh, standing ${$("standing").value} p/day, export ${$("export").value} p/kWh`
  );
  $("sizing-inputs-summary").textContent = parts.join(" · ");
}

$("run-sizing").addEventListener("click", async () => {
  if (!state.demand) {
    $("sizing-status").textContent = "Load or generate a profile first (Data section).";
    return;
  }
  const payload = buildPayload();
  if (!payload) return;
  // The sizing always uses the full demand / PV / EV profile.
  payload.system_type = "battery_ev_pv";
  const coarse = API.capabilities && API.capabilities.coarseGrid;
  payload.sizing = {
    pv_bounds: [Number($("size-pv-lower").value), Number($("size-pv-upper").value)],
    bess_bounds: [Number($("size-bess-lower").value), Number($("size-bess-upper").value)],
    pv_step: coarse ? 0.25 : 0.1,
    bess_step: coarse ? 0.5 : 0.2,
    mode: $("sizing-mode").value,
  };
  $("sizing-status").innerHTML =
    '<span class="spinner"></span>Optimising - this can take ~60 s...';
  $("run-sizing").disabled = true;
  try {
    const data = await API.size(payload);
    if (data.error) throw new Error(data.error);
    renderSizing(data);
    $("sizing-status").textContent = "Done.";
  } catch (error) {
    $("sizing-status").textContent = `Error: ${error.message}`;
  } finally {
    $("run-sizing").disabled = false;
  }
});

function renderSizing(data) {
  const projectYears = data.project_years || 30;
  const installYears = data.install_years || [];
  const startYear = installYears.length ? installYears[0] : 2021;
  const endYear = startYear + projectYears;

  const timeline = (units, years) => {
    const shades = ["#1d5eb8", "#34bbee", "#6a9fe0", "#a8c8f0"];
    const rows = units
      .map((u, k) => {
        const from = years[k] ?? startYear + k * 10;
        const to = years[k + 1] ?? endYear;
        const left = ((from - startYear) / projectYears) * 100;
        const width = ((to - from) / projectYears) * 100;
        return `
        <div class="timeline-row">
          <div class="timeline-label">BESS #${k + 1}</div>
          <div class="track">
            <div class="bar" style="left:${left}%;width:${width}%;background:${shades[k % shades.length]}">
              ${u.capacity_kwh.toFixed(1)} kWh &middot; ${from}-${to}
            </div>
          </div>
        </div>`;
      })
      .join("");
    const scale = [startYear];
    for (let y = startYear + 10; y < endYear; y += 10) scale.push(y);
    scale.push(endYear);
    return `
      <div class="timeline">
        <div class="timeline-row">
          <div class="timeline-label">PV</div>
          <div class="track">
            <div class="bar pv" style="left:0%;width:100%">${data.pv_size_kwp.toFixed(1)} kWp</div>
          </div>
        </div>
        ${rows}
        <div class="timeline-scale">${scale.map((y) => `<span>${y}</span>`).join("")}</div>
      </div>`;
  };

  const unitsTable = (units, years) => `
    <table class="responsive">
      <thead><tr>
        <th>#</th><th>Year</th><th>Price [£/kWh]</th><th>Size [kWh]</th>
        <th>Power [kW]</th><th>Lifetime [y]</th><th>Annual saving</th><th>SoH at end</th><th>NPV</th><th>AROI</th>
      </tr></thead>
      <tbody>
        ${units
          .map(
            (u, k) => `
          <tr>
            <td class="row-title">BESS #${k + 1}</td>
            <td data-label="Year">${years[k] ?? "-"}</td>
            <td data-label="Price [£/kWh]">${u.price_gbp_per_kwh.toFixed(0)}</td>
            <td data-label="Size [kWh]">${u.capacity_kwh.toFixed(2)}</td>
            <td data-label="Power [kW]">${u.power_kw.toFixed(2)}</td>
            <td data-label="Lifetime [y]">${u.lifetime_years.toFixed(0)}</td>
            <td data-label="Annual saving">${money(u.annual_savings_gbp)}</td>
            <td data-label="SoH at end">${u.soh_at_end_pct.toFixed(1)} %</td>
            <td data-label="NPV" class="${u.npv < 0 ? "neg" : "pos"}">${money(u.npv)}</td>
            <td data-label="AROI">${u.aroi_pct.toFixed(2)} %</td>
          </tr>`
          )
          .join("")}
      </tbody>
    </table>`;

  const scenario = (label, lifetime, units, years, projectNpv, projectAroi) => `
    <h3 class="section-title">${label} (${lifetime === null ? "per BESS" : `${Number(lifetime).toFixed(0)} y`}) &middot; ${units.length} BESS</h3>
    <p class="muted small">Project NPV ${money(projectNpv)} &middot; AROI ${projectAroi.toFixed(2)} %</p>
    ${timeline(units, years)}
    ${unitsTable(units, years)}`;

  const pvLabel = data.mode === "pv" ? "PV+BESS" : "PV (Only)";
  $("sizing-results").innerHTML = `
    <div class="cards">
      ${card(data.mode === "bess" ? "PV size (fixed)" : "Optimal PV size", data.pv_size_kwp.toFixed(1), "kWp")}
      ${card(`${pvLabel} NPV`, money(data.pv_npv), "")}
      ${data.bess_units.length ? card("Project NPV - warranty", money(data.project_npv), "") : ""}
      ${data.bess_units.length ? card("Project NPV - SoH-based", money(data.project_npv_soh), "") : ""}
    </div>
    <p class="muted small">
      ${pvLabel}: NPV ${money(data.pv_npv)} &middot; AROI ${data.pv_aroi_pct.toFixed(2)} % &middot;
      payback ${data.pv_payback_years === null ? "N/A" : `${data.pv_payback_years.toFixed(0)} y`} &middot;
      annual saving ${money(data.pv_annual_savings_gbp)}
    </p>
    ${decisionSummary(data)}
    ${data.charge_fractions && data.charge_fractions.length && data.bess_units.length
      ? `<p class="muted small">Night charging (optimised): winter ${Math.round(data.charge_fractions[0] * 100)}% &middot; spring ${Math.round(data.charge_fractions[1] * 100)}% &middot; summer ${Math.round(data.charge_fractions[2] * 100)}% &middot; autumn ${Math.round(data.charge_fractions[3] * 100)}%</p>`
      : ""}
    ${data.bess_units.length ? scenario("Warranty lifetime", data.bess_lifetime_years, data.bess_units, data.install_years, data.project_npv, data.project_aroi_pct) : ""}
    ${data.soh_bess_units.length ? scenario("SoH-based lifetime", null, data.soh_bess_units, data.soh_install_years, data.project_npv_soh, data.project_aroi_soh_pct) : ""}`;
}

/* --------------------------------------------------------------- results */
const money = (v) => (v === null || v === undefined ? "N/A" : `£${v.toLocaleString(undefined, { maximumFractionDigits: 0 })}`);
const money2 = (v) => (v === null || v === undefined ? "N/A" : `£${v.toLocaleString(undefined, { minimumFractionDigits: 2, maximumFractionDigits: 2 })}`);
const pct = (v) => (v === null || v === undefined ? "N/A" : `${v.toFixed(1)} %`);
const num = (v) => (v === null || v === undefined ? "N/A" : v.toFixed(2));

function formatPayback(row) {
  const horizon = row.details && row.details.payback_horizon_years;
  if (row.payback_years === null || row.payback_years === undefined) {
    return `N/A${horizon ? ` <span class="muted">(&gt; ${horizon} y)</span>` : ""}`;
  }
  return `${row.payback_years.toFixed(0)} y`;
}

function card(label, value, unit) {
  return `<div class="card"><div class="label">${label}</div><div class="value">${value}<span class="unit"> ${unit || ""}</span></div></div>`;
}

function renderResults(data) {
  const s = data.summary;

  $("cards").innerHTML = [
    card("Bill with PV+BESS", money2(s.bill_pv_bess), "/ year"),
    card("Saving vs no PV/BESS", money2(s.bill_no_pv_no_bess - s.bill_pv_bess), "/ year"),
    card("BESS SoH", pct(s.soh_pct), "after 1 year"),
    card("PV self-consumption", pct(s.self_consumption_with_bess_pct), `w/o BESS ${pct(s.self_consumption_without_bess_pct)}`),
    card("Self-sufficiency", pct(s.self_sufficiency_with_bess_pct), `w/o BESS ${pct(s.self_sufficiency_without_bess_pct)}`),
  ].join("");

  const billRows = [
    ["Electricity bill w/o PV, w/o BESS", s.bill_no_pv_no_bess],
    ["Electricity bill w/ PV, w/o BESS", s.bill_pv_no_bess],
    ["Electricity bill w/ PV and BESS", s.bill_pv_bess],
    ["Exported PV w/o BESS [kWh]", s.exported_without_bess_kwh],
    ["Exported PV w/ BESS [kWh]", s.exported_with_bess_kwh],
    ["Curtailed PV w/o BESS [kWh]", s.curtailed_without_bess_kwh],
    ["Curtailed PV w/ BESS [kWh]", s.curtailed_with_bess_kwh],
    ["BESS state of health after 1 year [%]", s.soh_pct],
    [`BESS SoH after ${s.bess_lifetime_years} years (linear decline) [%]`, s.soh_after_lifetime_pct],
  ];
  const billTable = `
    <table class="responsive">
      <thead><tr><th>One-year results</th><th>Value</th></tr></thead>
      <tbody>${billRows.map(([label, v]) => `<tr><td>${label}</td><td data-label="">${typeof v === "number" ? v.toFixed(2) : v}</td></tr>`).join("")}</tbody>
    </table>`;

  const cbaRows =
    data.system_type === "battery_only"
      ? data.cba.filter((row) => row.label.startsWith("BESS"))
      : data.cba;

  const cbaTable = `
    <table class="responsive">
      <thead><tr>
        <th>Cost-benefit analysis</th><th>Total savings</th><th>NPV</th>
        <th>AROI</th><th>Payback</th><th>Required Subsidy</th>
      </tr></thead>
      <tbody>
        ${cbaRows.map((row) => {
          const detail = row.details || {};
          let note = "";
          if (row.label === "PV" && detail.lifetime_years) {
            note = `· ${detail.lifetime_years} y lifetime`;
          } else if (row.label.startsWith("BESS (warrantied") && detail.lifetime_years) {
            note = `· ${detail.lifetime_years} y warranty`;
          } else if (row.label.includes("SoH-based") && detail.lifetime_years) {
            note = `· ${detail.lifetime_years} y expected`;
          }
          const years = note ? ` <span class="muted">${note}</span>` : "";
          return `
          <tr>
            <td class="row-title">${row.label}${years}</td>
            <td data-label="Total savings">${money(row.total_savings)}</td>
            <td data-label="NPV" class="${row.npv < 0 ? "neg" : "pos"}">${money(row.npv)}</td>
            <td data-label="AROI">${row.aroi_pct.toFixed(2)} %</td>
            <td data-label="Payback">${formatPayback(row)}</td>
            <td data-label="Required Subsidy">${num(row.subsidy)} ${row.subsidy_unit}</td>
          </tr>`;
        }).join("")}
      </tbody>
    </table>
    <p class="muted small" style="margin:-8px 0 14px">
      Payback &quot;N/A (&gt; X y)&quot; = the investment is not recovered within the analysed
      lifetime (X years): the PV lifetime, the BESS warranty, the expected BESS lifetime or the
      PV project lifetime respectively.
    </p>`;

  $("tables").innerHTML = billTable + cbaTable + renderMultiYear(data.multi_year);

  const fmtKw = (v) => `${v.toFixed(1)} kW`;
  drawChart($("chart-demand"), [
    { values: data.series.demand, color: "#1d5eb8", label: "Demand" },
  ], { format: fmtKw });
  drawChart($("chart-net-ev"), [
    { values: data.series.net_inc_ev, color: "#7a5ea8", label: "Demand + EV" },
  ], { format: fmtKw });
  drawChart($("chart-net"), [
    { values: data.series.net, color: "#5c6875", label: "Demand + EV - PV" },
  ], { format: fmtKw });
  drawChart($("chart-net-bess"), [
    { values: data.series.net_with_bess, color: "#1d5eb8", label: "Grid power" },
  ], { format: fmtKw });
  drawChart($("chart-pv"), [
    { values: data.series.pv, color: "#fca51f", label: "PV" },
  ], { format: fmtKw });
  drawChart($("chart-soc"), [
    { values: data.series.soc, color: "#d97b29", label: "SoC", width: 1.6 },
  ], { yMin: 0, yMax: 1, format: (v) => `${Math.round(v * 100)} %` });

  const sohDaily = data.series.soh_daily || [];
  if (sohDaily.length > 1) {
    const sohMin = Math.min(...sohDaily);
    drawChart($("chart-soh-year"), [
      { values: sohDaily, color: "#7a5ea8", label: "SoH", width: 1.6, step: true },
    ], {
      yMin: Math.max(0, sohMin - 1.5),
      yMax: 100,
      format: (v) => `${v.toFixed(0)} %`,
      xTicks: 5,
      xFormat: (i) => `${i + 1} d`,
    });
  }

  drawSohChart(s, data.multi_year);
}

/* SoH chart: linear decline, optional multi-year curve, 60% limit, year axis. */
function drawSohChart(summary, multiYear) {
  const loss = summary.annual_loss;
  const warranty = Math.max(1, Math.round(summary.bess_lifetime_years));
  // Year in which the linear decline reaches the 60% limit.
  const yearsToLimit = loss > 0 ? Math.ceil((1 - 0.6) / loss) : warranty;
  const simulated = multiYear ? [1, ...multiYear.soh_end_of_year] : null;
  const maxYears = Math.min(
    50,
    Math.max(warranty, yearsToLimit, simulated ? simulated.length - 1 : 0)
  );
  const linear = Array.from({ length: maxYears + 1 }, (_, y) =>
    Math.max(0, 1 - y * loss)
  );
  const series = [{ values: linear, color: "#b3261e", label: "Linear decline", width: 1.8 }];

  if (simulated) {
    series.push({
      values: simulated,
      color: "#1d5eb8",
      label: "Multi-year simulation",
      width: 1.8,
    });
  }

  const length = maxYears + 1;
  const padTo = (values) => {
    const out = new Array(length).fill(NaN);
    values.forEach((v, i) => {
      if (i < length) out[i] = v;
    });
    return out;
  };
  series.forEach((s) => {
    s.values = padTo(s.values);
  });
  series.push({
    values: new Array(length).fill(0.6),
    color: "#8a97a5",
    label: "60% lower limit",
    dash: [6, 4],
    width: 1.2,
  });

  const finite = series.flatMap((s) => s.values).filter((v) => !Number.isNaN(v));
  const yMin = Math.max(0, Math.min(0.55, Math.min(...finite) - 0.03));
  drawChart($("chart-soh"), series, {
    yMin,
    yMax: 1.0,
    format: (v) => `${Math.round(v * 100)} %`,
    xTicks: Math.min(maxYears + 1, 11),
    xFormat: (i) => `${i} y`,
    vLines: [
      {
        x: warranty,
        color: "#d97b29",
        label: `Warranty ${warranty} y`,
        dash: [5, 4],
      },
    ],
  });
}

/* Extra decision metrics for the sizing results. */
function decisionSummary(data) {
  const bessSaving = (units) => units.reduce((sum, u) => sum + u.annual_savings_gbp, 0);
  const bessCapex = (units) => units.reduce((sum, u) => sum + u.capex, 0);
  const rows = [
    ["PV AROI (Only)", `${data.pv_aroi_pct.toFixed(2)} %`],
    ["Annual saving - PV (Only)", money(data.pv_annual_savings_gbp)],
  ];
  if (data.bess_units.length) {
    const warrantyDelta = data.project_npv - data.pv_npv;
    const sohDelta = data.project_npv_soh - data.pv_npv;
    rows.push(
      ["Project AROI - warranty lifetime", `${data.project_aroi_pct.toFixed(2)} %`],
      ["Project AROI - SoH-based lifetime", `${data.project_aroi_soh_pct.toFixed(2)} %`],
      ["BESS (Only) saving - sum over units (warranty)", money(bessSaving(data.bess_units))],
      ["BESS (Only) saving - sum over units (SoH-based)", money(bessSaving(data.soh_bess_units))],
      [
        "PV+BESS saving - sum over units (warranty)",
        money(data.pv_annual_savings_gbp + bessSaving(data.bess_units)),
      ],
      [
        "PV+BESS saving - sum over units (SoH-based)",
        money(data.pv_annual_savings_gbp + bessSaving(data.soh_bess_units)),
      ],
      ["BESS (Only) capital cost (warranty)", money(bessCapex(data.bess_units))],
      ["BESS (Only) capital cost (SoH-based)", money(bessCapex(data.soh_bess_units))],
      ["Battery vs no battery - warranty", money(warrantyDelta), warrantyDelta < 0 ? "neg" : "pos"],
      ["Battery vs no battery - SoH-based", money(sohDelta), sohDelta < 0 ? "neg" : "pos"]
    );
  }
  return `
    <h3 class="section-title">Decision summary</h3>
    <table class="responsive">
      <thead><tr><th>Indicator</th><th>Value</th></tr></thead>
      <tbody>${rows
        .map(
          ([label, value, cls]) =>
            `<tr><td>${label}</td><td data-label="" class="${cls || ""}">${value}</td></tr>`
        )
        .join("")}</tbody>
    </table>`;
}

/* Optional multi-year simulation (capacity fade affecting dispatch). */
function renderMultiYear(m) {
  if (!m) return "";
  const lifetime =
    m.lifetime_years === null
      ? "not reached within the horizon"
      : `${m.lifetime_years} years`;
  const rows = m.soh_end_of_year
    .map(
      (soh, i) => `
      <tr>
        <td class="row-title">Year ${i + 1}</td>
        <td data-label="Capacity [kWh]">${m.capacity_start_of_year[i].toFixed(2)}</td>
        <td data-label="SoH [%]">${(soh * 100).toFixed(2)}</td>
        <td data-label="Annual saving [£]">${m.annual_savings[i].toFixed(0)}</td>
        <td data-label="Cumulative NPV [£]" class="${m.cumulative_npv[i] < 0 ? "neg" : "pos"}">${m.cumulative_npv[i].toFixed(0)}</td>
      </tr>`
    )
    .join("");
  return `
    <h3 class="section-title">Multi-year simulation (capacity fade)</h3>
    <p class="muted small">
      Lifetime to minimum SoH: <strong>${lifetime}</strong> ·
      NPV ${money(m.npv)} · AROI ${m.aroi_pct.toFixed(2)} % ·
      payback ${m.payback_years === null ? "N/A" : `${m.payback_years.toFixed(0)} y`}
    </p>
    <div class="preview-scroll">
      <table class="responsive">
        <thead><tr>
          <th>Year</th><th>BESS capacity [kWh]</th><th>SoH [%]</th>
          <th>Annual saving [£]</th><th>Cumulative NPV [£]</th>
        </tr></thead>
        <tbody>${rows}</tbody>
      </table>
    </div>`;
}

/* --------------------------------------------------------------- pdf report */
function analysisSummaryText() {
  return (
    `Tariff ${$("tariff-preset").value === "FT" ? "Flat" : "Economy 7"} · ` +
    `BESS ${$("bess-kwh").value} kWh / ${$("bess-kw").value} kW · ` +
    `PV ${$("gen-pv-kwp").value} kWp · discount ${$("cba-interest").value}%`
  );
}

function sizingSummaryText() {
  return (
    `PV ${$("size-pv-lower").value}-${$("size-pv-upper").value} kWp · ` +
    `BESS ${$("size-bess-lower").value}-${$("size-bess-upper").value} kWh · ` +
    `tariff ${$("tariff-preset").value === "FT" ? "Flat" : "Economy 7"} · ` +
    `discount ${$("cba-interest").value}%`
  );
}

/* Build a print-only report and let the browser save it as PDF. */
async function exportReport(kind) {
  const isSizing = kind === "sizing";
  const container = isSizing ? $("sizing-results") : $("tables");
  if (!container || !container.innerHTML.trim()) {
    alert("Run the tool first - there is nothing to export yet.");
    return;
  }

  const report = document.createElement("div");
  report.id = "print-report";

  let chartsHtml = "";
  if (!isSizing) {
    document.querySelectorAll(".charts canvas").forEach((canvas) => {
      if (!canvas.width) return;
      const figure = canvas.closest("figure");
      const caption = figure ? figure.querySelector("figcaption")?.textContent ?? "" : "";
      chartsHtml += `<figure class="report-chart">
        <img src="${canvas.toDataURL("image/png")}" alt="${caption}">
        <figcaption>${caption}</figcaption>
      </figure>`;
    });
  }

  report.innerHTML = `
    <header class="report-header">
      <h1>PV-BESS ${isSizing ? "Sizing" : "Analysis"} Report</h1>
      <p>${new Date().toLocaleString()}</p>
      <p>${isSizing ? sizingSummaryText() : analysisSummaryText()}</p>
    </header>
    <div class="report-body">${container.innerHTML}</div>
    ${chartsHtml}
    <footer class="report-footer">
      &copy; Ahmed A.Raouf Mohamed - PV-BESS Tool (PVBT) V 2.0 (Beta). Generated with the
      PV-BESS Tool. Please cite: A. A. R. Mohamed, R. J. Best,
      X. A. Liu and D. J. Morrow, "A Comprehensive Robust Techno-Economic Analysis and
      Sizing Tool for the Small-Scale PV and BESS," IEEE Transactions on Energy
      Conversion, 2021, doi:10.1109/TEC.2021.3107103.
    </footer>`;

  document.body.appendChild(report);
  document.body.classList.add("printing");

  // Wait for the chart images to be decoded before opening the print dialog,
  // otherwise the PDF can come out without the charts.
  await Promise.all(
    [...report.querySelectorAll("img")].map((img) =>
      img.decode ? img.decode().catch(() => {}) : Promise.resolve()
    )
  );
  await new Promise((resolve) => requestAnimationFrame(() => setTimeout(resolve, 80)));

  window.print();
  setTimeout(() => {
    document.body.classList.remove("printing");
    report.remove();
  }, 800);
}

$("export-analysis-pdf").addEventListener("click", () => exportReport("analysis"));
$("export-sizing-pdf").addEventListener("click", () => exportReport("sizing"));

/* ----------------------------------------------------------------- chart */
function drawChart(canvas, series, opts = {}) {
  const dpr = window.devicePixelRatio || 1;
  const width = canvas.clientWidth || 600;
  const height = Number(canvas.getAttribute("height")) || 180;
  canvas.width = width * dpr;
  canvas.height = height * dpr;
  canvas.style.height = `${height}px`;
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, width, height);
  // Round joins avoid the miter spike that sharp night-time "V" shapes would
  // otherwise draw below the zero line.
  ctx.lineJoin = "round";
  ctx.lineCap = "round";

  const hasXTicks = Boolean(opts.xTicks);
  const pad = { l: 52, r: 10, t: 8, b: hasXTicks ? 44 : 24 };
  const maxLen = Math.max(1, ...series.map((s) => s.values.length));

  let min = Infinity;
  let max = -Infinity;
  for (const s of series) {
    for (const v of s.values) {
      if (Number.isNaN(v)) continue;
      if (v < min) min = v;
      if (v > max) max = v;
    }
  }
  if (opts.yMin !== undefined) min = opts.yMin; else min = Math.min(min, 0);
  if (opts.yMax !== undefined) max = opts.yMax; else max = Math.max(max, 0);
  if (max - min < 1e-9) max = min + 1;

  const xAt = (i) =>
    pad.l + (width - pad.l - pad.r) * (maxLen <= 1 ? 0 : i / (maxLen - 1));
  const yAt = (v) => pad.t + (height - pad.t - pad.b) * (1 - (v - min) / (max - min));

  // Horizontal grid and y labels.
  ctx.strokeStyle = "#e7ecf1";
  ctx.fillStyle = "#8a97a5";
  ctx.font = "10px Segoe UI, sans-serif";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  for (let g = 0; g <= 4; g++) {
    const v = min + ((max - min) * g) / 4;
    const y = yAt(v);
    ctx.beginPath();
    ctx.moveTo(pad.l, y);
    ctx.lineTo(width - pad.r, y);
    ctx.stroke();
    ctx.fillText(opts.format ? opts.format(v) : v.toFixed(1), pad.l - 6, y);
  }

  // Optional x-axis ticks.
  if (hasXTicks) {
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (let k = 0; k < opts.xTicks; k++) {
      const i = Math.round(((maxLen - 1) * k) / Math.max(1, opts.xTicks - 1));
      const x = xAt(i);
      ctx.strokeStyle = "#c9d3dc";
      ctx.beginPath();
      ctx.moveTo(x, height - pad.b + 2);
      ctx.lineTo(x, height - pad.b + 6);
      ctx.stroke();
      ctx.fillStyle = "#8a97a5";
      ctx.fillText(opts.xFormat ? opts.xFormat(i) : String(i), x, height - pad.b + 8);
    }
  }

  // Optional vertical reference lines (e.g. the BESS warranty year).
  if (opts.vLines) {
    for (const line of opts.vLines) {
      const x = xAt(line.x);
      ctx.strokeStyle = line.color || "#8a97a5";
      ctx.lineWidth = 1.2;
      ctx.setLineDash(line.dash || [5, 4]);
      ctx.beginPath();
      ctx.moveTo(x, pad.t);
      ctx.lineTo(x, height - pad.b);
      ctx.stroke();
      ctx.setLineDash([]);
      if (line.label) {
        ctx.fillStyle = line.color || "#8a97a5";
        ctx.textAlign = "left";
        ctx.textBaseline = "top";
        ctx.fillText(line.label, x + 3, pad.t + 2);
      }
    }
  }

  // Series (NaN breaks the line, dash supported).
  for (const s of series) {
    ctx.strokeStyle = s.color;
    ctx.lineWidth = s.width || 1.4;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    let started = false;
    let previous = null;
    s.values.forEach((v, i) => {
      if (Number.isNaN(v)) {
        started = false;
        previous = null;
        return;
      }
      const x = xAt(i);
      const y = yAt(v);
      if (!started) {
        ctx.moveTo(x, y);
        started = true;
      } else if (s.step) {
        // Stepwise (stairs) line.
        ctx.lineTo(x, yAt(previous));
        ctx.lineTo(x, y);
      } else {
        ctx.lineTo(x, y);
      }
      previous = v;
    });
    ctx.stroke();
  }
  ctx.setLineDash([]);

  // Legend.
  if (opts.showLegend !== false) {
    ctx.textAlign = "left";
    ctx.textBaseline = "top";
    const legendY = hasXTicks ? height - 16 : height - 17;
    let lx = pad.l + 2;
    for (const s of series) {
      if (!s.label) continue;
      ctx.fillStyle = s.color;
      ctx.fillRect(lx, legendY + 1, 8, 8);
      ctx.fillStyle = "#5c6875";
      ctx.fillText(s.label, lx + 11, legendY - 1);
      lx += 17 + ctx.measureText(s.label).width + 12;
    }
  }
}

/* ------------------------------------------------------------------ init */
applyPreset("DT");
refreshEvSummary();
applySizingMode();

// Rough time estimates, longer in the in-browser (Pyodide) build.
const browserEngine = Boolean(API.capabilities && API.capabilities.coarseGrid);
$("run-time-hint").textContent = browserEngine
  ? "Estimated run time: 15-30 s in this browser version."
  : "Estimated run time: a few seconds.";
$("multiyear-time-hint").textContent = browserEngine
  ? "Adds ~30-60 s in the browser."
  : "Adds a few seconds.";
$("pcns-time-hint").textContent = browserEngine
  ? "Estimated: 30-60 s in this browser version."
  : "Estimated: 5-10 s.";
$("sizing-time-hint").textContent = browserEngine
  ? 'Estimated: 1-3 min in this browser version. If the browser shows "This page isn\'t responding", click Wait - it is still computing.'
  : 'Estimated: 20-60 s. If the browser shows "This page isn\'t responding", click Wait - it is still computing.';
if (browserEngine) {
  $("browser-limit-note").textContent =
    "Browser version (light): reduced optimisation grid (0.25 kWp / 0.5 kWh) and no PVGIS - use the full Python package for finer results.";
  $("browser-limit-note").classList.remove("hidden");
}
