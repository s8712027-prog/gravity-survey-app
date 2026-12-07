// 主畫面：資料（內建＋上傳）→ 範圍 → 背景執行緒池算天空圖 → 天空圖（三個圖層）、這個方向、讀出與可信度、下一步、匯出；中英切換。
import { summarize, loosest } from "./engine/survey.js";
import { ang2pix, npix, angleDeg } from "./engine/geometry.js";
import { pyMod } from "./engine/numeric.js";
import { VERSION } from "./version.js";
import { parseTable, timeOf, buildUploadedNode, arcsecToKm, ARCSEC } from "./engine/upload.js";
import { CANDIDATES, massGrid, currentPosterior, drawTruths, pairedSE } from "./engine/plan.js";
import { gofCandidates } from "./engine/gof.js";
import { nightPlan, jdOfDate, eclToEq } from "./engine/sky.js";
import { eclipticExclusion, FIENGA2020, TIDAL_MIN_R } from "./engine/tidal.js";

const DATA_URL = new URL("./data/nodes.json", import.meta.url).href;
const RADII = [50, 100, 200, 400, 800];
const PSIS = [-45, 0, 45];
const CURVE_RADII = [50, 60, 70, 85, 100, 125, 150, 200, 250, 300, 400, 500, 600, 800, 1000];
const RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"];
const CAT = { light: ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"],
  dark: ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"] };
const FLIP_SEEDS = Array.from({ length: 40 }, (_, i) => 301 + i);
const EARTH_MODES = { known: ["視為已知", "known"], shared: ["測距資料共用一份", "shared by the ranging sets"], each: ["每組測距資料各自估", "fitted by each ranging set"] };
const EARTH_SETTING = { known: "known", shared: "shared_by_ranging_sets", each: "fitted_per_ranging_set" };
const EARTH_RADIO = { "0": "known", "2": "shared", "1": "each" };
// 物理強化 1b：這次的結果是不是「古柏帶環一起估」算的（看結果的設定，不看目前的選項）
const ringFitted = () => !!(state.settings && state.settings.kuiper_ring === "fitted_shared_44AU");
const $ = (s) => document.querySelector(s);

const state = { payload: null, selected: new Set(), radii: new Set([50, 100, 200, 400]), results: {}, view: null, logQ: null,
  detected: null, readouts: {}, setupMs: null, running: false, settings: null, layer: "limit", probe: null, detail: null,
  flip: null, eig: null, sky: null, uploads: {}, upload: null, status: null, lang: "zh", customRadii: [], gof: {}, earth: "shared", ring: true };   // 物理強化 1c：預設照參考星曆的做法（地球軌道與環質量都從資料估）
try { state.lang = localStorage.getItem("gs-lang") || ((navigator.language || "").toLowerCase().startsWith("zh") ? "zh" : "en"); } catch { /* 私密模式 */ }
const T = (zh, en) => (state.lang === "en" ? en : zh);
const psiName = (psi) => ({ "-45": T("偏南 45°", "45° south"), "0": T("正東", "due east"), "45": T("偏北 45°", "45° north") })[String(psi)];
const labelOf = (id) => {
  if (id.startsWith("joint:")) return T("共用地球：", "Shared Earth: ") + id.slice(6).split("+").map(labelOf).join(T("＋", " + "));   // 1a-2 的合併節點
  const nd = state.payload.nodes[id]; return (nd && (nd.label[state.lang] || nd.label.zh)) || id;
};
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);

// ── 執行緒池 ──
const NW = Math.max(1, Math.min(4, (navigator.hardwareConcurrency || 2) - 1));
let workers = [], seq = 0;
const pending = new Map();
function call(w, msg, transfer) {
  return new Promise((resolve, reject) => {
    const id = ++seq;
    pending.set(id, { resolve, reject });
    w.postMessage({ ...msg, id }, transfer || []);
  });
}
function onMsg(ev) {
  const m = ev.data, p = pending.get(m.id);
  if (!p) return;
  pending.delete(m.id);
  if (m.type === "error") p.reject(new Error(m.message)); else p.resolve(m);
}
async function initPool() {
  const t0 = performance.now();
  workers = Array.from({ length: NW }, () => { const w = new Worker(new URL("./worker.js", import.meta.url), { type: "module" }); w.onmessage = onMsg; return w; });
  await Promise.all(workers.map((w) => call(w, { type: "init", dataUrl: DATA_URL })));
  // 物理強化 1c：背景執行緒一開始是原模型的引擎；預設不是原模型時照目前的選項重建一次
  if (state.earth !== "known" || state.ring) await Promise.all(workers.map((w) => call(w, { type: "options", earth: state.earth !== "known", ring: state.ring })));
  return performance.now() - t0;
}

// ── 語言 ──
function applyLang() {
  document.documentElement.lang = state.lang === "en" ? "en" : "zh-Hant";
  document.querySelectorAll("[data-en]").forEach((el) => {
    if (el.dataset.zh === undefined) el.dataset.zh = el.innerHTML;
    el.innerHTML = state.lang === "en" ? el.dataset.en : el.dataset.zh;
  });
  $("#lang").textContent = state.lang === "en" ? "中文" : "English";
  $("#version").textContent = T(`版本 ${VERSION.app}（引擎 ${VERSION.engine.slice(0, 12)}、資料 ${VERSION.data.slice(0, 12)}）`,
    `Version ${VERSION.app} (engine ${VERSION.engine.slice(0, 12)}, data ${VERSION.data.slice(0, 12)})`);
  if (state.status) setStatus(...state.status);
  if (state.payload) { renderInputs(); renderUnits(); renderCandidates(); }
  drawMap(); probeText(); renderReadout(); renderTrust(); renderDetail(); renderEig(); renderSky(); renderUploadReport();
}

// ── 畫面：資料與範圍 ──
function renderInputs() {
  const list = $("#node-list");
  list.innerHTML = "";
  for (const [id, nd] of Object.entries(state.payload.nodes)) {
    const lab = document.createElement("label");
    const years = nd.years.filter((_, i) => nd.has_data[i]);
    lab.innerHTML = `<input type="checkbox" value="${esc(id)}"> ${esc(labelOf(id))}<span class="cite">${esc(nd.label.cite)}；${T("有資料的格", "bins with data")} ${new Set(years).size}、${Math.floor(Math.min(...years))}–${Math.floor(Math.max(...years))}</span>`;
    const cb = lab.querySelector("input");
    cb.checked = state.selected.has(id);
    cb.addEventListener("change", () => { cb.checked ? state.selected.add(id) : state.selected.delete(id); markStale(); syncPresets(); });
    list.appendChild(lab);
  }
  const rl = $("#radius-list");
  rl.innerHTML = "";
  for (const R of [...new Set([...RADII, ...state.customRadii])].sort((a, b) => a - b)) {
    const lab = document.createElement("label");
    lab.innerHTML = `<input type="checkbox" value="${R}"> ${R}`;
    const cb = lab.querySelector("input");
    cb.checked = state.radii.has(R);
    cb.addEventListener("change", () => { cb.checked ? state.radii.add(R) : state.radii.delete(R); });
    rl.appendChild(lab);
  }
  syncPresets();
}
// 自訂距離：50–1000 AU，取到 0.1 AU；加進清單並勾起來
function addCustomRadius() {
  const v = Number($("#r-custom").value);
  if (!Number.isFinite(v) || v < 50 || v > 1000) { setStatus("自訂距離要在 50–1000 AU 之間。", "Custom distance must be between 50 and 1000 AU.", "err"); return; }
  const R = Math.round(v * 10) / 10;
  if (!RADII.includes(R) && !state.customRadii.includes(R)) state.customRadii.push(R);
  state.radii.add(R);
  $("#r-custom").value = "";
  renderInputs();
  setStatus(`已加入 ${R} AU（已勾選）。按「計算」。`, `Added ${R} AU (selected). Press Compute.`);
}
function syncPresets() {
  const cur = [...state.selected].sort().join("|");
  document.querySelectorAll("[data-preset]").forEach((b) => {
    b.setAttribute("aria-selected", String([...state.payload.variants[b.dataset.preset]].sort().join("|") === cur));
  });
}
// 物理強化 1a／1a-2：地球軌道視為已知、測距資料共用一份、或每組各自估。
//   引擎只分「有沒有地球欄」（共用與各自估都有；背景執行緒重建引擎）；共用時，計算前再把選到的測距資料併成一個節點。
async function setEarth() {
  const v = EARTH_RADIO[$("input[name=earth]:checked").value];
  if (v === state.earth) return;
  if (state.running) {
    const back = Object.keys(EARTH_RADIO).find((k) => EARTH_RADIO[k] === state.earth);
    $(`input[name=earth][value="${back}"]`).checked = true;
    setStatus("正在計算，算完再切換地球軌道。", "Computing: switch Earth's orbit after it finishes.", "err");
    return;
  }
  const rebuild = (v === "known") !== (state.earth === "known");
  state.earth = v;
  document.querySelectorAll("input[name=earth]").forEach((r) => (r.disabled = true));
  try {
    if (rebuild) await Promise.all(workers.map((w) => call(w, { type: "options", earth: v !== "known", ring: state.ring })));
    const cleared = rebuild && clearResults();
    const [zh, en] = EARTH_MODES[v];
    setStatus(`地球軌道改成「${zh}」。${cleared ? "上一次的結果已清掉，" : ""}按「計算」。`, `Earth's orbit: ${en}. ${cleared ? "Previous results cleared. " : ""}Press Compute.`);
  } finally {
    document.querySelectorAll("input[name=earth]").forEach((r) => (r.disabled = false));
  }
}
// 物理強化 1b：古柏帶環的質量一起估（全部資料共用一份；engine/ring.js）。背景執行緒照目前的地球軌道選項重建引擎。
async function setRing() {
  const v = $("input[name=ring]:checked").value === "1";
  if (v === state.ring) return;
  if (state.running) {
    $(`input[name=ring][value="${state.ring ? "1" : "0"}"]`).checked = true;
    setStatus("正在計算，算完再切換古柏帶環。", "Computing: switch the Kuiper-belt ring after it finishes.", "err");
    return;
  }
  state.ring = v;
  document.querySelectorAll("input[name=ring]").forEach((r) => (r.disabled = true));
  try {
    await Promise.all(workers.map((w) => call(w, { type: "options", earth: state.earth !== "known", ring: v })));
    const cl = clearResults() ? ["上一次的結果已清掉，", "Previous results cleared. "] : ["", ""];
    setStatus(v ? `古柏帶環改成「一起估環質量」。${cl[0]}按「計算」。` : `古柏帶環改成「不估」（原模型）。${cl[0]}按「計算」。`,
      v ? `Kuiper-belt ring: mass fitted together. ${cl[1]}Press Compute.` : `Kuiper-belt ring: not fitted (original model). ${cl[1]}Press Compute.`);
  } finally {
    document.querySelectorAll("input[name=ring]").forEach((r) => (r.disabled = false));
  }
}
// 引擎重建（地球軌道「視為已知」↔ 其他、古柏帶環）之後，背景執行緒裡沒有上一次的選擇，舊結果留在畫面上，
//   點方向、切距離會出錯（v0.2.4 就有：TypeError: ids is not iterable；強化 1b 在瀏覽器裡抓到）。所以一起清掉；有清回傳 true。
function clearResults() {
  if (!state.settings) return false;
  state.results = {}; state.readouts = {}; state.view = null; state.probe = null; state.detail = null; state.flip = null; state.eig = null; state.sky = null; state.gof = {};
  state.settings = null; state.ringFit = null;
  $("#card-detail").hidden = true; $("#eig-out").innerHTML = ""; $("#sky-out").innerHTML = "";
  ["#exp-csv", "#exp-json", "#exp-png", "#eig-run", "#sky-run"].forEach((q) => ($(q).disabled = true));
  renderTabs(); drawMap(); renderReadout(); probeText(); renderTrust();
  return true;
}
function markStale() {
  if (Object.keys(state.results).length) setStatus("資料改了：按「計算」重算。", "Data changed: press Compute to recompute.");
}
function setStatus(zh, en, cls = "") {
  state.status = [zh, en, cls];
  const s = $("#status"); s.textContent = T(zh, en); s.className = `muted small ${cls}`;
}
function setBar(f) { $("#bar").style.width = `${Math.round(100 * f)}%`; }

// ── 計算 ──
async function run() {
  const ids = [...state.selected];
  const radii = [...state.radii].sort((a, b) => a - b);
  if (!ids.length) { setStatus("至少勾一組資料。", "Select at least one data set.", "err"); return; }
  if (!radii.length) { setStatus("至少勾一個距離。", "Select at least one distance.", "err"); return; }
  const nsides = $("input[name=res]:checked").value === "16" ? [8, 16] : [8];
  state.running = true; $("#run").disabled = true;
  state.results = {}; state.readouts = {}; state.view = null; state.probe = null; state.detail = null; state.flip = null; state.eig = null; state.sky = null; state.gof = {};
  $("#card-detail").hidden = true;
  state.settings = { nodes: ids, data_sets: ids, radii, nsides, psis: PSIS, workers: NW, earth_orbit: EARTH_SETTING[state.earth], kuiper_ring: state.ring ? "fitted_shared_44AU" : "not_fitted" };
  try {
    setStatus("準備資料（每個背景執行緒各建一份）…", "Preparing data (one copy per background thread)…"); setBar(0);
    const t0 = performance.now();
    // 1a-2：共用地球時，兩組以上的測距資料併成一個節點；引擎、決定的資料組、匯出都用併好的清單（settings.nodes），原本的選擇留在 data_sets
    if (state.earth === "shared") state.settings.nodes = (await Promise.all(workers.map((w) => call(w, { type: "joint", ids }))))[0].ids;
    const sel = await Promise.all(workers.map((w) => call(w, { type: "select", ids: state.settings.nodes })));
    state.setupMs = { select: performance.now() - t0, perWorker: sel.map((s) => s.ms) };
    state.logQ = sel[0].logQ; state.detected = sel[0].detected; state.lim = sel[0].lim;
    state.ringFit = state.ring ? { mass: sel[0].ringMass, sigma: sel[0].ringMassSigma, check: sel[0].ringCheck || null } : null;   // 1d：各組各自估＋一致性
    const total = radii.length * nsides.reduce((s, n) => s + npix(n), 0);
    let done = 0;
    for (const ns of nsides) {
      for (const R of radii) {
        const P = npix(ns), chunk = ns === 8 ? 24 : 48;
        const rows = new Array(P);
        const tasks = [];
        for (let p0 = 0; p0 < P; p0 += chunk) tasks.push([p0, Math.min(P, p0 + chunk)]);
        const t1 = performance.now();
        let next = 0;
        await Promise.all(workers.map(async (w) => {
          while (next < tasks.length) {
            const [p0, p1] = tasks[next++];
            const r = await call(w, { type: "chunk", R, nside: ns, p0, p1, psis: PSIS });
            for (const row of r.rows) rows[row.pix] = row;
            done += p1 - p0; setBar(done / total);
            const pc = Math.round(100 * done / total);
            setStatus(`算 ${R} AU（${P} 個方向）… ${pc}%`, `Computing ${R} AU (${P} directions)… ${pc}%`);
          }
        }));
        const sec = (performance.now() - t1) / 1000;
        const sum = summarize(rows, R);
        (state.results[R] ||= {})[ns] = { rows, summary: sum, seconds: sec };
        if (!state.view || !state.results[state.view]) state.view = R;
        renderTabs(); drawMap(); await renderReadout();
      }
    }
    setBar(1);
    const tt = Object.values(state.results).flatMap((x) => Object.entries(x).map(([ns, v]) => `${v.summary.R} AU×${npix(+ns)}：${v.seconds.toFixed(1)} s`));
    setStatus(`完成（地球軌道：${EARTH_MODES[state.earth][0]}；古柏帶環：${state.ring ? "一起估" : "不估"}；${NW} 個背景執行緒；準備 ${(state.setupMs.select / 1000).toFixed(1)} s；${tt.join("、")}）。`,
      `Done (Earth's orbit: ${EARTH_MODES[state.earth][1]}; Kuiper-belt ring: ${state.ring ? "fitted" : "not fitted"}; ${NW} background threads; setup ${(state.setupMs.select / 1000).toFixed(1)} s; ${tt.join(", ")}).`);
    ["#exp-csv", "#exp-json", "#exp-png", "#eig-run", "#sky-run"].forEach((s) => ($(s).disabled = false));
    runFlip();
  } catch (e) {
    setStatus(`出錯：${e.message.split("\n")[0]}`, `Error: ${e.message.split("\n")[0]}`, "err"); console.error(e);
  } finally {
    state.running = false; $("#run").disabled = false;
  }
}

// 翻號空臂（可信度標示）：40 次分給各執行緒
async function runFlip() {
  try {
    const t0 = performance.now();
    const parts = workers.map((_, k) => FLIP_SEEDS.filter((_, i) => i % workers.length === k));
    const res = (await Promise.all(workers.map((w, k) => call(w, { type: "flip", seeds: parts[k] })))).flatMap((r) => r.result);
    const lq = res.map((r) => r.logQ).sort((a, b) => a - b);
    state.flip = { n: res.length, falseDetections: res.filter((r) => r.detected).length, logQ_max: lq[lq.length - 1], logQ_median: lq[Math.floor(lq.length / 2)],
      logQ_real: state.logQ, rank: lq.filter((v) => v < state.logQ).length, ms: performance.now() - t0, seeds: FLIP_SEEDS };
  } catch (e) { state.flip = { error: e.message.split("\n")[0] }; }
  renderTrust();
}

function finest(R) {
  const r = state.results[R];
  if (!r) return null;
  const ns = Math.max(...Object.keys(r).map(Number));
  return { nside: ns, ...r[ns] };
}

// ── 天空圖（黃道座標、Hammer–Aitoff、黃經向左增加、中心 λ＝0°） ──
const lookupCache = {};
function canvasLookup(W, H, nside) {
  const key = `${W}x${H}x${nside}`;
  if (lookupCache[key]) return lookupCache[key];
  const L = new Int32Array(W * H).fill(-1);
  const s2 = Math.SQRT2;
  for (let py = 0; py < H; py++) for (let px = 0; px < W; px++) {
    const X = ((px + 0.5) / W) * 4 * s2 - 2 * s2, Y = s2 - ((py + 0.5) / H) * 2 * s2;
    if (X * X / 8 + Y * Y / 2 > 1) continue;
    const z = Math.sqrt(1 - (X / 4) ** 2 - (Y / 2) ** 2);
    const lon = 2 * Math.atan2(z * X, 2 * (2 * z * z - 1));
    const lat = Math.asin(Math.max(-1, Math.min(1, z * Y)));
    L[py * W + px] = ang2pix(nside, pyMod(-lon * 180 / Math.PI, 360), lat * 180 / Math.PI);
  }
  return (lookupCache[key] = L);
}
function hammer(lamDeg, betaDeg, W, H) {
  let lon = -pyMod(lamDeg + 180, 360) + 180;           // 黃經向左增加
  lon *= Math.PI / 180; const lat = betaDeg * Math.PI / 180;
  const d = Math.sqrt(1 + Math.cos(lat) * Math.cos(lon / 2));
  const X = 2 * Math.SQRT2 * Math.cos(lat) * Math.sin(lon / 2) / d, Y = Math.SQRT2 * Math.sin(lat) / d;
  return [(X + 2 * Math.SQRT2) / (4 * Math.SQRT2) * W, (Math.SQRT2 - Y) / (2 * Math.SQRT2) * H];
}
const dark = () => matchMedia("(prefers-color-scheme: dark)").matches;
function hexRgb(h) { return [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16)); }
const RAMP_RGB = RAMP.map(hexRgb);
function rampColor(f) {
  const ramp = dark() ? [...RAMP_RGB].reverse() : RAMP_RGB;
  const x = Math.max(0, Math.min(1, f)) * (ramp.length - 1), i = Math.min(ramp.length - 2, Math.floor(x)), t = x - i;
  return ramp[i].map((v, k) => Math.round(v + t * (ramp[i + 1][k] - v)));
}
const catColor = (i) => (dark() ? CAT.dark : CAT.light)[i % 8];
function scaleOf(sum) {
  const lo = Math.log10(sum.min), hi = Math.log10(sum.max);
  return { lo, hi: hi > lo ? hi : lo + 1e-6 };
}
// 每個方向「最鬆的運動方向」那一筆（天空圖、圖層、匯出都用它）
const entryOf = (row) => loosest(row.per);
function drawMap() {
  const cv = $("#map"), ctx = cv.getContext("2d");
  const W = cv.width, H = cv.height;
  const css = getComputedStyle(document.documentElement);
  ctx.fillStyle = css.getPropertyValue("--surface"); ctx.fillRect(0, 0, W, H);
  $("#map-key").textContent = mapKey();
  const f = state.view && finest(state.view);
  if (!f) { $("#legend").innerHTML = ""; return; }
  const L = canvasLookup(W, H, f.nside);
  const sc = scaleOf(f.summary);
  let cols;
  if (state.layer === "dom") cols = f.rows.map((r) => hexRgb(catColor(entryOf(r).dom ?? 0)));
  else if (state.layer === "ring") cols = f.rows.map((r) => rampColor(entryOf(r).ring ?? 0));
  else cols = f.summary.loose.map((m) => Number.isFinite(m) ? rampColor((Math.log10(m) - sc.lo) / (sc.hi - sc.lo)) : [200, 200, 200]);
  const img = ctx.createImageData(W, H);
  for (let i = 0; i < W * H; i++) {
    const p = L[i];
    if (p < 0) continue;
    const c = cols[p];
    img.data[4 * i] = c[0]; img.data[4 * i + 1] = c[1]; img.data[4 * i + 2] = c[2]; img.data[4 * i + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  ctx.lineWidth = 1; ctx.strokeStyle = "rgba(255,255,255,0.55)";
  for (let b = -60; b <= 60; b += 30) {
    ctx.beginPath(); ctx.lineWidth = b === 0 ? 2 : 1;
    for (let l = -180; l <= 180; l += 2) { const [x, y] = hammer(l, b, W, H); l === -180 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); }
    ctx.stroke();
  }
  ctx.lineWidth = 1;
  for (let l = 0; l < 360; l += 30) {
    ctx.beginPath();
    for (let b = -90; b <= 90; b += 2) { const [x, y] = hammer(l + 1e-9, b, W, H); b === -90 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); }
    ctx.stroke();
  }
  const k = Math.max(1, W / Math.max(1, cv.getBoundingClientRect().width));
  ctx.fillStyle = css.getPropertyValue("--ink"); ctx.font = `${Math.round(12 * k)}px system-ui, sans-serif`; ctx.textAlign = "center";
  for (const l of [0, 60, 120, 240, 300]) { const [x, y] = hammer(l, 0, W, H); ctx.fillText(`${l}°`, x, y - 4 * k); }
  if (state.layer === "limit") {
    ctx.font = `bold ${Math.round(18 * k)}px system-ui, sans-serif`; ctx.textBaseline = "middle";
    for (const [key, sym] of [["tightest", "+"], ["loosest", "×"]]) {
      const g = f.summary[key]; if (!g) continue; const [x, y] = hammer(g.lam, g.beta, W, H);
      ctx.fillText(sym, x, y);
    }
    ctx.textBaseline = "alphabetic";
  }
  if (state.probe) { const [x, y] = hammer(state.probe.lam, state.probe.beta, W, H); ctx.strokeStyle = css.getPropertyValue("--ink"); ctx.lineWidth = 2 * k; ctx.beginPath(); ctx.arc(x, y, 7 * k, 0, 2 * Math.PI); ctx.stroke(); }
  drawLegend(sc, f);
}
function mapKey() {
  if (state.layer === "dom") return T("顏色＝這個方向資訊占比最大的那組資料（最鬆的運動方向）；點一個方向看各組的占比與拿掉它的上限。",
    "Colour = the data set carrying the largest share of information in that direction (loosest direction of motion); tap a direction for shares and leave-one-out limits.");
  if (state.layer === "ring" && ringFitted()) return T("古柏帶環已經和攝動體一起估、扣掉了，這個圖層沒有意義（全部是 0）。要看盲區，把古柏帶環改成「不估」再算。",
    "The Kuiper-belt ring was fitted together with the perturber and removed, so this layer is empty (all 0). To see the blind spot, set the ring to “not fitted” and compute again.");
  if (state.layer === "ring") return T("顏色越深＝點質量和黃道面上的環（39.4、44、47.8 AU）越分不清（cos² 越接近 1）。擬合過古柏帶環的星曆，在深色的方向可能已經吸收了訊號。",
    "Darker = a point mass is harder to tell apart from a ring in the ecliptic (39.4, 44, 47.8 AU; cos² closer to 1). Ephemerides that fit a Kuiper-belt ring may already have absorbed the signal in dark directions.");
  return T("顏色越接近底色＝上限越緊、越醒目＝越鬆；＋ 最緊的方向、× 最鬆的方向；灰色＝所有質量都被排除（只在有偵測時出現）；粗線是黃道，黃經向左增加。",
    "Closer to the background = tighter limit, more saturated = looser; + tightest direction, × loosest; grey = every mass excluded (only with a detection); the thick line is the ecliptic, longitude increases to the left.");
}
function drawLegend(sc, f) {
  const el = $("#legend");
  el.innerHTML = "";
  if (state.layer === "dom") {
    state.settings.nodes.forEach((id, i) => {
      const sw = document.createElement("span"); sw.className = "swatch";
      sw.innerHTML = `<i style="background:${catColor(i)}"></i>${esc(labelOf(id))}`;
      el.appendChild(sw);
    });
    return;
  }
  const lo = document.createElement("span"), hi = document.createElement("span"), cv = document.createElement("canvas");
  if (state.layer === "ring") { lo.textContent = "cos² 0"; hi.textContent = T("1（分不清）", "1 (indistinguishable)"); }
  else { lo.textContent = fmt(10 ** sc.lo); hi.textContent = `${fmt(10 ** sc.hi)} ${T("地球質量", "Earth masses")}`; }
  cv.width = 240; cv.height = 12;
  const ctx = cv.getContext("2d");
  for (let x = 0; x < 240; x++) { const c = rampColor(x / 239); ctx.fillStyle = `rgb(${c})`; ctx.fillRect(x, 0, 1, 12); }
  el.append(lo, cv, hi);
}
function fmt(m) {
  if (m === null || m === undefined) return T("整個排除", "all excluded");
  if (!Number.isFinite(m)) return T("沒有資訊", "no information");
  return m >= 10 ? m.toFixed(1) : m >= 1 ? m.toFixed(2) : m.toPrecision(2);
}
function renderTabs() {
  const el = $("#radius-tabs");
  el.innerHTML = "";
  for (const R of Object.keys(state.results).map(Number).sort((a, b) => a - b)) {
    const b = document.createElement("button");
    b.type = "button"; b.className = "chip"; b.setAttribute("role", "tab");
    b.textContent = `${R} AU`; b.setAttribute("aria-selected", String(R === state.view));
    b.addEventListener("click", async () => { state.view = R; renderTabs(); drawMap(); await renderReadout(); probeText(); if (state.probe) requestDetail(); });
    el.appendChild(b);
  }
}
function probeAt(ev, click) {
  const cv = $("#map"), r = cv.getBoundingClientRect();
  const px = (ev.clientX - r.left) / r.width * cv.width, py = (ev.clientY - r.top) / r.height * cv.height;
  const f = state.view && finest(state.view);
  if (!f) return;
  const p = canvasLookup(cv.width, cv.height, f.nside)[Math.floor(py) * cv.width + Math.floor(px)];
  if (p === undefined || p < 0) return;
  const row = f.rows[p];
  state.probe = { lam: row.lam, beta: row.beta, pix: p, nside: f.nside };
  drawMap(); probeText();
  if (click) requestDetail();
}
function probeText() {
  const f = state.view && finest(state.view), pr = state.probe, el = $("#probe");
  if (!f || !pr || pr.nside !== f.nside) { el.textContent = T("點天空圖上的任一點，看那個方向的數字、上限曲線、各組資料的貢獻。", "Tap any point on the map for its numbers, the limit-vs-distance curve and each data set's contribution."); return; }
  const row = f.rows[pr.pix], e = entryOf(row);
  const per = row.per.map((x) => `${psiName(x.psi)} ${fmt(x.m_up)}`).join(T("；", "; "));
  el.innerHTML = T(`<b>黃經 ${row.lam.toFixed(1)}°、黃緯 ${row.beta.toFixed(1)}°、${state.view} AU</b>：99% 上限 ${fmt(f.summary.loose[pr.pix])} 地球質量（最鬆的運動方向）。各運動方向：${per}。決定的資料組：${esc(labelOf(state.settings.nodes[e.dom ?? 0]))}（${Math.round(100 * (e.domShare ?? 0))}%）；${ringFitted() ? "古柏帶環已一起估" : `盲區 cos² ${(e.ring ?? 0).toFixed(2)}`}。`,
    `<b>Longitude ${row.lam.toFixed(1)}°, latitude ${row.beta.toFixed(1)}°, ${state.view} AU</b>: 99% limit ${fmt(f.summary.loose[pr.pix])} Earth masses (loosest direction of motion). By direction of motion: ${per}. Deciding data set: ${esc(labelOf(state.settings.nodes[e.dom ?? 0]))} (${Math.round(100 * (e.domShare ?? 0))}%); ${ringFitted() ? "Kuiper-belt ring fitted" : `blind-spot cos² ${(e.ring ?? 0).toFixed(2)}`}.`);
}

// ── 這個方向：上限曲線、每組資料的貢獻、盲區 ──
let detailSeq = 0;
async function requestDetail() {
  const pr = state.probe;
  if (!pr || !state.view) return;
  const my = ++detailSeq;
  $("#card-detail").hidden = false;
  $("#detail-head").textContent = T("計算中…", "Computing…");
  try {
    const r = await call(workers[my % workers.length], { type: "detail", q: { lam: pr.lam, beta: pr.beta, R: state.view, psis: PSIS, radii: [...new Set([...CURVE_RADII, state.view])].sort((a, b) => a - b) } });
    if (my !== detailSeq) return;
    state.detail = r.result;
    $("#exp-curve").disabled = false;
    renderDetail();
  } catch (e) { $("#detail-head").textContent = `${T("出錯", "Error")}：${e.message.split("\n")[0]}`; }
}
function renderDetail() {
  const d = state.detail;
  if (!d) return;
  $("#detail-head").innerHTML = T(`<b>黃經 ${d.lam.toFixed(1)}°、黃緯 ${d.beta.toFixed(1)}°</b>（${d.R} AU 的上限 ${fmt(d.excludedAll ? null : d.m_up)} 地球質量；運動方向 ${psiName(d.psi)}）`,
    `<b>Longitude ${d.lam.toFixed(1)}°, latitude ${d.beta.toFixed(1)}°</b> (limit at ${d.R} AU: ${fmt(d.excludedAll ? null : d.m_up)} Earth masses; motion ${psiName(d.psi)})`);
  drawCurve(d.curve);
  $("#curve-table").innerHTML = `<thead><tr><th>${T("距離（AU）", "Distance (AU)")}</th><th>${T("99% 上限（地球質量）", "99% limit (Earth masses)")}</th><th>${T("上限 ÷ R³", "Limit ÷ R³")}</th><th>${T("盲區 cos²", "Blind cos²")}</th></tr></thead><tbody>` +
    d.curve.map((c) => `<tr><td>${c.R}</td><td>${fmt(c.excludedAll ? null : c.m_up)}</td><td>${Number.isFinite(c.m_up) && !c.excludedAll ? (c.m_up / c.R ** 3).toExponential(2) : "—"}</td><td>${ringFitted() ? "—" : c.ring.toFixed(3)}</td></tr>`).join("") + "</tbody>";
  const rows = (d.loo.length ? d.loo : d.per).map((q) => {
    const without = q.m_up_without === undefined ? "—" : fmt(q.excludedAll_without ? null : q.m_up_without);
    let note = "";
    if (q.m_up_without !== undefined && Number.isFinite(q.m_up_without) && Number.isFinite(d.m_up)) {
      const ratio = q.m_up_without / d.m_up;
      note = Math.abs(ratio - 1) < 0.005 ? T("幾乎沒影響", "almost no effect") : ratio < 1 ? T(`拿掉反而緊 ${(100 * (1 - ratio)).toFixed(0)}%：這組在這方向有一點正向擾動（b＞0）`, `${(100 * (1 - ratio)).toFixed(0)}% tighter without it: this set has a slight positive fluctuation here (b > 0)`)
        : T(`拿掉會放寬 ×${ratio.toFixed(2)}`, `looser ×${ratio.toFixed(2)} without it`);
    }
    return `<tr><td>${esc(labelOf(q.id))}</td><td>${(100 * q.share).toFixed(1)}%</td><td>${without}</td><td class="left">${note}</td></tr>`;
  });
  $("#contrib").innerHTML = `<thead><tr><th>${T("資料組", "Data set")}</th><th>${T("資訊占比", "Information share")}</th><th>${T("拿掉它的上限", "Limit without it")}</th><th class="left">${T("說明", "Note")}</th></tr></thead><tbody>${rows.join("")}</tbody>`;
  if (ringFitted() && state.ringFit) {
    const rf = state.ringFit;
    $("#blind").innerHTML = T(`<b>古柏帶環</b>：環（黃道面、44 AU）的質量和攝動體一起估，全部資料共用一份：估計 ${rf.mass.toExponential(2)} ± ${rf.sigma.toExponential(2)} 地球質量（相對於參考星曆已有的環）。這裡的上限已經是環質量自由時的上限，不用再放寬。`,
      `<b>Kuiper-belt ring</b>: the ring's mass (ecliptic, 44 AU) is fitted together with the perturber, one value shared by all data sets: ${rf.mass.toExponential(2)} ± ${rf.sigma.toExponential(2)} Earth masses (relative to the ring already in the reference ephemeris). The limit here already allows a free ring mass; no further loosening is needed.`) + ringCheckHtml(rf.check);
    return;
  }
  const ring = d.ring;
  $("#blind").innerHTML = T(`<b>盲區</b>：這個方向的點質量和 ${d.ringR ?? "—"} AU 的黃道環訊號 cos² ＝ ${ring.toFixed(3)}。` +
      (ring >= 0.9 ? `幾乎分不清：如果參考星曆擬合過古柏帶環，這裡的上限可能放寬到約 ×${d.ringFreeFactor.toFixed(2)}。` : ring >= 0.5 ? `部分相似：環質量自由時上限約放寬 ×${d.ringFreeFactor.toFixed(2)}。` : "分得清楚。"),
    `<b>Blind spot</b>: a point mass here and an ecliptic ring at ${d.ringR ?? "—"} AU have signal cos² = ${ring.toFixed(3)}. ` +
      (ring >= 0.9 ? `Almost indistinguishable: if the reference ephemeris fitted a Kuiper-belt ring, the limit here could loosen by about ×${d.ringFreeFactor.toFixed(2)}.` : ring >= 0.5 ? `Partly similar: with a free ring mass the limit loosens by about ×${d.ringFreeFactor.toFixed(2)}.` : "Clearly distinguishable."));
}
function drawCurve(curve) {
  const pts = curve.filter((c) => !c.excludedAll && Number.isFinite(c.m_up) && c.m_up > 0);
  const el = $("#curve");
  if (pts.length < 2) { el.innerHTML = `<p class="muted small">${T("這個方向沒有足夠的有限上限可畫。", "Not enough finite limits to draw for this direction.")}</p>`; return; }
  const W = 600, H = 240, ml = 56, mr = 12, mt = 10, mb = 34;
  const xs = (R) => ml + (Math.log10(R) - Math.log10(50)) / (Math.log10(1000) - Math.log10(50)) * (W - ml - mr);
  const lmin = Math.floor(Math.log10(Math.min(...pts.map((p) => p.m_up)))), lmax = Math.ceil(Math.log10(Math.max(...pts.map((p) => p.m_up))));
  const ys = (m) => mt + (lmax - Math.log10(m)) / Math.max(1e-9, lmax - lmin) * (H - mt - mb);
  const last = pts[pts.length - 1];
  const ref = [50, 1000].map((R) => [xs(R), ys(last.m_up * (R / last.R) ** 3)]);
  let g = "";
  for (let e = lmin; e <= lmax; e++) g += `<line x1="${ml}" x2="${W - mr}" y1="${ys(10 ** e)}" y2="${ys(10 ** e)}" class="grid"/><text x="${ml - 6}" y="${ys(10 ** e) + 4}" class="tick" text-anchor="end">${10 ** e >= 1 ? 10 ** e : (10 ** e).toPrecision(1)}</text>`;
  for (const R of [50, 100, 200, 500, 1000]) g += `<text x="${xs(R)}" y="${H - mb + 16}" class="tick" text-anchor="middle">${R}</text>`;
  const path = pts.map((p, i) => `${i ? "L" : "M"}${xs(p.R).toFixed(1)},${ys(p.m_up).toFixed(1)}`).join("");
  const dots = pts.map((p) => `<circle cx="${xs(p.R).toFixed(1)}" cy="${ys(p.m_up).toFixed(1)}" r="4" class="dot"><title>${p.R} AU: ${fmt(p.m_up)}</title></circle><circle cx="${xs(p.R).toFixed(1)}" cy="${ys(p.m_up).toFixed(1)}" r="12" class="hit"><title>${p.R} AU: ${fmt(p.m_up)}</title></circle>`).join("");
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${T("99% 質量上限隨距離（對數座標）", "99% mass limit vs distance (log-log)")}">
    <clipPath id="cp"><rect x="${ml}" y="${mt}" width="${W - ml - mr}" height="${H - mt - mb}"/></clipPath>${g}
    <line x1="${ml}" x2="${W - mr}" y1="${H - mb}" y2="${H - mb}" class="axis"/>
    <path d="M${ref[0][0]},${ref[0][1]}L${ref[1][0]},${ref[1][1]}" class="ref" clip-path="url(#cp)"/>
    <path d="${path}" class="line"/>${dots}
    <text x="${W - mr}" y="${H - 4}" class="tick" text-anchor="end">${T("距離（AU）", "distance (AU)")}</text>
    <text x="${ml + 4}" y="${mt + 12}" class="tick">${T("地球質量", "Earth masses")}</text></svg>
    <p class="muted small">${T("實線：99% 上限；虛線：照「質量 ∝ 距離³」從最遠一點往回畫，遠處只量得到 質量 ÷ 距離³。", "Solid: 99% limit; dashed: mass ∝ distance³ drawn back from the farthest point — far away only mass ÷ distance³ is measured.")}</p>`;
}

// ── 擬合優度（照自己誤差欄的上傳節點）：只扣干擾參數；有偵測時再扣讀出列出的候選方向（取最能解釋的那個）──
// 1a-2：併進合併節點的上傳資料，擬合優度用它自己的節點算（自己估地球軌道）
const givenIds = () => (state.settings ? state.settings.data_sets.filter((id) => state.uploads[id] && state.uploads[id].report.errors === "given") : []);
async function ensureGof(R, f, ro) {
  const ids = givenIds(), key = `${R}_${f.nside}`;
  if (!ids.length || state.gof[key]) return false;
  const hs = gofCandidates(ro, R);
  state.gof[key] = { pending: true };
  try {
    const res = (await call(workers[0], { type: "gof", ids, hs })).result;
    state.gof[key] = { R, hs, res, fail: res.some((g) => g.fail) };
  } catch (e) { state.gof[key] = { error: e.message.split("\n")[0] }; }
  return true;
}
function gofLines() {
  const R = state.view, f = R && finest(R), g = f && state.gof[`${R}_${f.nside}`];
  if (!g || g.pending) return givenIds().length ? [T("擬合優度計算中…", "Goodness of fit running…")] : [];
  if (g.error) return [T(`擬合優度出錯（${esc(g.error)}）`, `Goodness of fit failed (${esc(g.error)})`)];
  return g.res.map((x) => {
    const v = x.tmpl || x.nuis, lim = x.tmpl ? x.limit_tmpl : x.limit_nuis, bad = v.ratio > lim;
    const cand = { primary: T("主方向", "main direction"), mirror: T("鏡像", "mirror"), antipode: T("對蹠", "antipode"), other: T("另一區", "other region") }[x.which] || "";
    const what = x.tmpl ? T(`扣掉候選方向中最能解釋的攝動體（${cand}；共 ${x.n_cands} 個候選）之後`, `after removing the best-fitting candidate perturber (${cand}; ${x.n_cands} candidates)`) : T("只扣軌道與偏差", "after removing orbit and offsets only");
    const verdict = bad
      ? T(`<span class="err">殘差配不上你的誤差欄${x.tmpl ? "：所有候選方向的攝動體都解釋不掉，誤差欄可能漏了系統差，這個偵測不可信" : "：誤差欄可能低估"}</span>`,
        `<span class="err">the residuals do not fit your errors${x.tmpl ? ": no candidate perturber can explain them; your errors may miss systematics, so this detection is not trustworthy" : ": your errors may be too small"}</span>`)
      : T(x.tmpl ? "殘差和誤差欄相符：多出來的散佈可以用這個攝動體解釋" : "殘差和誤差欄相符", x.tmpl ? "the residuals fit your errors: the extra scatter is explained by this perturber" : "the residuals fit your errors");
    return T(`<b>擬合優度</b>（${esc(labelOf(x.id))}，${what}）：χ² ÷ 自由度 ＝ ${v.ratio.toFixed(2)}（自由度 ${v.dof}；誤差欄正確時 99% 上界 ${lim.toFixed(2)}${x.tmpl ? `；只扣軌道與偏差時 ${x.nuis.ratio.toFixed(2)}` : ""}）——${verdict}。`,
      `<b>Goodness of fit</b> (${esc(labelOf(x.id))}, ${what}): χ² ÷ dof = ${v.ratio.toFixed(2)} (dof ${v.dof}; 99% bound if your errors are right ${lim.toFixed(2)}${x.tmpl ? `; orbit and offsets only ${x.nuis.ratio.toFixed(2)}` : ""}) — ${verdict}.`);
  });
}

// ── 讀出、可信度、摘要表 ──
async function renderReadout() {
  const R = state.view, f = R && finest(R), el = $("#readout");
  if (!f) { el.textContent = T("還沒算。", "Not computed yet."); $("#summary").innerHTML = ""; $("#tidal").innerHTML = ""; return; }
  let ro = state.readouts[`${R}_${f.nside}`];
  if (!ro) {
    if (!state.detected) ro = { detected: false, radiusDeg: 180 };
    else ro = (await call(workers[0], { type: "readout", rows: f.rows.map((r) => ({ ...r, per: r.per.map((e) => ({ ...e })) })), R })).result;
    state.readouts[`${R}_${f.nside}`] = ro;
  }
  const s = f.summary;
  const q = T(`log Q＝${state.logQ.toFixed(2)}（要 ≥ ${Math.log(100).toFixed(2)} 才算偵測）`, `log Q = ${state.logQ.toFixed(2)} (detection needs ≥ ${Math.log(100).toFixed(2)})`);
  if (!ro.detected) {
    el.innerHTML = T(`<p class="head">沒偵測。可信半徑 180°（資料沒有指向任何方向）。</p>
      <p>在 ${R} AU：最緊的方向（黃經 ${s.tightest.lam.toFixed(0)}°、黃緯 ${s.tightest.beta.toFixed(0)}°）排除比 ${fmt(s.min)} 地球質量重的天體；
      一半的天空排除到 ${fmt(s.median)}；最鬆的方向（黃經 ${s.loosest.lam.toFixed(0)}°、黃緯 ${s.loosest.beta.toFixed(0)}°）也排除到 ${fmt(s.max)}。</p>
      <p class="muted small">${q}。</p>`,
    `<p class="head">No detection. Credible radius 180° (the data point to no direction).</p>
      <p>At ${R} AU: the tightest direction (longitude ${s.tightest.lam.toFixed(0)}°, latitude ${s.tightest.beta.toFixed(0)}°) excludes bodies heavier than ${fmt(s.min)} Earth masses;
      half the sky is excluded down to ${fmt(s.median)}; even the loosest direction (longitude ${s.loosest.lam.toFixed(0)}°, latitude ${s.loosest.beta.toFixed(0)}°) excludes ${fmt(s.max)}.</p>
      <p class="muted small">${q}.</p>`);
  } else if (ro.status !== "ok") {
    el.innerHTML = `<p class="head">${esc(T(ro.text, "Detected, but at this distance no direction explains every data set with one common mass: the perturber is not at this distance (or a premise of the data is wrong)."))}</p>` +
      `<p class="muted small">${q}${T("。", ".")}</p>`;
  } else {
    const m = ro.primary;
    const head = T(ro.text, `Detected: most likely direction longitude ${m.lam.toFixed(1)}°, latitude ${m.beta.toFixed(1)}°, credible radius ${ro.radiusDeg.toFixed(1)}°.`);
    const at = (x) => T(`黃經 ${x.lam.toFixed(1)}°、黃緯 ${x.beta.toFixed(1)}°，半徑 ${x.radiusDeg.toFixed(1)}°`, `longitude ${x.lam.toFixed(1)}°, latitude ${x.beta.toFixed(1)}°, radius ${x.radiusDeg.toFixed(1)}°`);
    const tw = (x, zh, en) => (x.status === "alive" ? T(`${zh}那一側也還沒被排除（${at(x)}）`, `the ${en} side is not excluded either (${at(x)})`)
      : x.status === "within_primary" ? T(`${zh}和主方向是同一區`, `the ${en} lies inside the main region`) : T(`${zh}已排除`, `the ${en} is excluded`));
    const oth = ro.other ? T(`另外還有一區沒被排除（${at(ro.other)}）。`, `One more region is not excluded (${at(ro.other)}). `) : "";
    el.innerHTML = `<p class="head">${esc(head)}</p>` +
      T(`<p>最可能的質量約 ${fmt(m.mHat)} 地球質量（${R} AU）。${tw(ro.mirror, "黃道鏡像", "ecliptic mirror")}；${tw(ro.antipode, "對蹠", "antipode")}。${oth}</p>
        <p class="muted small">可信區域要求每一組資料都能用同一個質量解釋（原模型的一致性檢定），所以比天空圖上沒塗灰的範圍小；半徑含一個格距（${ro.spacing.toFixed(1)}°），補格點之間的部分。${s.nExcluded} / ${s.n} 個方向所有質量都被排除（圖上灰色）。</p>`,
        `<p>Most likely mass about ${fmt(m.mHat)} Earth masses (${R} AU). ${tw(ro.mirror, "黃道鏡像", "ecliptic mirror").replace(/^t/, "T")}; ${tw(ro.antipode, "對蹠", "antipode")}. ${oth}</p>
        <p class="muted small">The credible region requires every data set to be explained by one common mass (the original model's consistency test), so it is smaller than the area left uncoloured on the map; the radius includes one grid spacing (${ro.spacing.toFixed(1)}°) to cover the gaps between grid points. ${s.nExcluded} / ${s.n} directions have every mass excluded (grey on the map).</p>`) +
      `<p class="muted small">${q}${T("。", ".")}</p>`;
  }
  if (ro.detected && state.settings.data_sets.length === 1) {
    el.innerHTML += `<p class="warn small">${T("只選了一組資料：一組資料對方向的約束很弱，主方向可能偏很多（只用一組土星測距的測試：攝動體 0.05–0.4 地球質量時主方向偏了約 120°，1 地球質量也偏 28°；真值常落在鏡像或另一區，0.2 地球質量那次不在任何一個圓裡）。鏡像、對蹠和另一區都要一起看；可信圓是在四組資料的合成世界上驗證的，一組資料時不保證圈得到。",
      "Only one data set is selected: it barely constrains the direction, so the main direction can be far off (in a test with one Saturn ranging set the main direction was about 120° off for a 0.05–0.4 Earth-mass perturber and still 28° off at 1 Earth mass; the truth was often in the mirror or the other region, and at 0.2 Earth masses it was in none of the circles). Look at the mirror, the antipode and any other region too; the credible circles were checked on synthetic worlds with four data sets and are not guaranteed with one.")}</p>`;
  }
  const gk = state.gof[`${R}_${f.nside}`];
  if (ro.detected && gk && gk.fail) {
    el.innerHTML += `<p class="err small">${T("警告：照你誤差欄的資料，殘差配不上誤差欄（見下面的擬合優度）。這個偵測可能只是誤差欄漏了系統差。", "Warning: for data using your own error column the residuals do not fit those errors (see the goodness of fit below). This detection may only mean the errors miss systematics.")}</p>`;
  }
  if (await ensureGof(R, f, ro)) { renderTrust(); if (state.view === R) await renderReadout(); return; }
  const t = $("#summary");
  const rows = Object.keys(state.results).map(Number).sort((a, b) => a - b).map((R2) => {
    const g = finest(R2), x = g.summary;
    return `<tr><td>${R2} AU</td><td>${fmt(x.min)}</td><td>${fmt(x.median)}</td><td>${fmt(x.max)}</td><td>${x.tidalMedian.toExponential(2)}</td><td>${npix(g.nside)}</td><td>${g.seconds.toFixed(1)}</td><td>${Math.round(100 * x.exactShare)}%</td></tr>`;
  });
  t.innerHTML = `<thead><tr><th>${T("距離", "Distance")}</th><th>${T("最緊", "Tightest")}</th><th>${T("中位數", "Median")}</th><th>${T("最鬆", "Loosest")}</th><th>${T("中位數÷R³", "Median÷R³")}</th><th>${T("方向", "Directions")}</th><th>${T("秒", "s")}</th><th>${T("精確算", "Exact")}</th></tr></thead><tbody>${rows.join("")}</tbody>`;
  $("#tidal").innerHTML = tidalHtml();
}
// 物理強化 2：黃道上的排除距離（照潮汐比例換算），對照 Fienga et al. 2020（engine/tidal.js；04_物理強化.md「2」）
function tidalHtml() {
  const Rs = Object.keys(state.results).map(Number).filter((R) => R >= TIDAL_MIN_R).sort((a, b) => a - b);
  if (!Rs.length) return T(`要和已發表的 P9 約束（Fienga et al. 2020）對照，加算 ${TIDAL_MIN_R} AU 以上的距離。`,
    `To compare with the published P9 constraints (Fienga et al. 2020), add a distance of ${TIDAL_MIN_R} AU or more.`);
  const R = Rs[Rs.length - 1], g = finest(R), ro = eclipticExclusion(g.rows, g.summary.loose, R);
  const tApp = Number.isFinite(state.lim) ? (-2 * state.lim).toFixed(1) : "?";
  const [a5, b5] = FIENGA2020.bracket[5], [a10, b10] = FIENGA2020.bracket[10];
  const cmp = T(`對照：Fienga et al. 2020 用 INPOP19a（全部星曆資料，每個位置把整個星曆重擬合，χ² 準則 3σ）得到 5 地球質量在 ${a5}–${b5} AU、10 地球質量在 ${a10}–${b10} AU 之間開始有可接受的區域。兩邊的資料和準則都不同（他們的門檻是 Δχ² 約 ${FIENGA2020.dchi2}，這裡是 ${tApp}），數字不能直接比；見「怎麼讀」。`,
    `Compare: Fienga et al. 2020, with INPOP19a (all ephemeris data, the whole ephemeris refitted for every position, a 3σ χ² criterion), find acceptable zones starting between ${a5} and ${b5} AU for 5 Earth masses and between ${a10} and ${b10} AU for 10 Earth masses. Data and criteria differ (their threshold is Δχ² ≈ ${FIENGA2020.dchi2}, here ${tApp}), so the numbers are not directly comparable; see “How to read”.`);
  const head = T(`<b>黃道上的排除距離</b>（${R} AU、黃緯 0° 那一圈 ${ro.n} 個方向）：`, `<b>Exclusion distance on the ecliptic</b> (${R} AU, the ${ro.n} directions at ecliptic latitude 0°): `);
  if (ro.unbounded) return head + T("黃道上有方向沒有資訊，給不出來。", "some ecliptic directions carry no information, so none is given.") + " " + cmp;
  if (ro.allExcluded) return head + T("黃道上每個方向的質量都被排除（有偵測），不適用。", "every mass is excluded in every ecliptic direction (a detection), so this does not apply.");
  return head + T(`最鬆的方向在黃經 ${ro.lam.toFixed(0)}°，上限 ${fmt(ro.E)} 地球質量。這麼遠時上限和距離的三次方成正比（潮汐），所以黃道上每個方向都排除 5 地球質量到約 <b>${Math.round(ro.Y[5])} AU</b>、10 地球質量到約 <b>${Math.round(ro.Y[10])} AU</b>（換算誤差 ≤ 1%；只看黃道，黃極附近鬆得多）。`,
    `the loosest direction is at ecliptic longitude ${ro.lam.toFixed(0)}°, upper limit ${fmt(ro.E)} Earth masses. At these distances the limit scales with the cube of the distance (tidal), so every ecliptic direction excludes 5 Earth masses out to about <b>${Math.round(ro.Y[5])} AU</b> and 10 Earth masses out to about <b>${Math.round(ro.Y[10])} AU</b> (scaling error ≤ 1%; ecliptic only, near the ecliptic poles the limits are much looser).`) + " " + cmp;
}
function renderTrust() {
  const el = $("#trust");
  if (!state.settings) { el.innerHTML = ""; return; }
  const lines = [];
  const fl = state.flip;
  if (!fl) lines.push(T("可信度：翻號空臂計算中…", "Trust: sign-flip null arm running…"));
  else if (fl.error) lines.push(T(`可信度：翻號空臂出錯（${esc(fl.error)}）`, `Trust: sign-flip null arm failed (${esc(fl.error)})`));
  else {
    const ok = fl.falseDetections <= 2;
    lines.push(T(`<b>可信度：翻號空臂</b>（擬合後殘差每格隨機 ±1，${fl.n} 次）假偵測 <b>${fl.falseDetections} / ${fl.n}</b>（標準 ≤ 2）${ok ? "" : "：<span class=\"err\">超過，這份資料的雜訊結構可能被當成訊號，結果要小心讀</span>"}；翻號後 log Q 最大 ${fl.logQ_max.toFixed(2)}、中位數 ${fl.logQ_median.toFixed(2)}；真實資料 ${fl.logQ_real.toFixed(2)}，高於 ${fl.rank} / ${fl.n} 次翻號。`,
      `<b>Trust: sign-flip null arm</b> (post-fit residuals randomly ±1 per bin, ${fl.n} runs): false detections <b>${fl.falseDetections} / ${fl.n}</b> (standard ≤ 2)${ok ? "" : ": <span class=\"err\">exceeded — noise structure may be read as signal; read results with care</span>"}; flipped log Q max ${fl.logQ_max.toFixed(2)}, median ${fl.logQ_median.toFixed(2)}; real data ${fl.logQ_real.toFixed(2)}, above ${fl.rank} / ${fl.n} flips.`));
    lines.push(T("翻號會打掉殘差的短程相關，測不到相關造成的假偵測（原模型 R2 另有 AR(1) 空臂）。", "Flipping removes short-range correlation, so it cannot catch false detections caused by it (the original model's R2 adds an AR(1) null arm)."));
  }
  for (const id of state.settings.data_sets) {
    const u = state.uploads[id];
    if (!u) continue;
    lines.push(uploadTrustLine(id, u, true));
  }
  lines.push(...gofLines());
  el.innerHTML = lines.map((x) => `<p>${x}</p>`).join("");
}
function uploadTrustLine(id, u, inTrust = false) {
  const unit = u.report.unit;
  if (u.report.errors === "given") {
    const used = median(u.report.sigma_after_m || u.report.sigma_after_km || []);
    const re = (u.report.sigma_reestimated_m || u.report.sigma_reestimated_km || []).filter((x) => x !== null);
    const r = re.length ? median(re) / used : NaN;
    const cmp = Number.isFinite(r)
      ? T(`；若重估會是 ${median(re).toPrecision(3)} ${unit}（×${r.toFixed(2)}）${r > 1.5 ? "：散佈比誤差欄大——可能漏了系統差，也可能是真的訊號，看下面的擬合優度" : ""}`,
        `; re-estimation would give ${median(re).toPrecision(3)} ${unit} (×${r.toFixed(2)})${r > 1.5 ? ": the scatter exceeds your errors — missing systematics or a real signal; see the goodness of fit below" : ""}`)
      : T("；這份表重估不了（每格只有一點），沒有比較", "; this table cannot be re-estimated (one point per bin), so no comparison");
    return T(`<b>照你的誤差欄</b>（${esc(labelOf(id))}，沒有重估，各點獨立）：每格 σ 中位數 ${used.toPrecision(3)} ${unit}${cmp}。`
      + (inTrust ? "上面的翻號空臂分不開「誤差欄漏了系統差」和「強的真訊號」（強訊號翻號後還在），這份資料以擬合優度為準。" : ""),
      `<b>Your error column</b> (${esc(labelOf(id))}, not re-estimated, points independent): median per-bin σ ${used.toPrecision(3)} ${unit}${cmp}.`
      + (inTrust ? " The sign-flip null arm above cannot tell missing systematics from a strong real signal (a strong signal survives the flips); for this data set, go by the goodness of fit." : ""));
  }
  const after = median(u.report.sigma_after_m || u.report.sigma_after_km || []);
  const beforeArr = (u.report.sigma_before_m || u.report.sigma_before_km || []).filter((x) => x !== null);
  if (!beforeArr.length) return T(`<b>誤差重估</b>（${esc(labelOf(id))}）：表上沒有誤差欄，只用重估的；每格 σ 中位數 ${after.toPrecision(3)} ${unit}。`,
    `<b>Error re-estimation</b> (${esc(labelOf(id))}): no error column, re-estimated only; median per-bin σ ${after.toPrecision(3)} ${unit}.`);
  const before = median(beforeArr);
  return T(`<b>誤差重估</b>（${esc(labelOf(id))}）：照你的誤差欄（各點獨立），每格 σ 中位數 ${before.toPrecision(3)} ${unit} → 重估後 ${after.toPrecision(3)} ${unit}（×${(after / before).toFixed(2)}）。${after / before > 1.5 ? "差很多：照原本的誤差欄會把系統差當成訊號。" : ""}`,
    `<b>Error re-estimation</b> (${esc(labelOf(id))}): from your error column (points independent), median per-bin σ ${before.toPrecision(3)} ${unit} → re-estimated ${after.toPrecision(3)} ${unit} (×${(after / before).toFixed(2)}).${after / before > 1.5 ? " Large difference: the original error column would read systematics as signal." : ""}`);
}
function median(a) { if (!a.length) return NaN; const s = [...a].sort((x, y) => x - y); const n = s.length; return n % 2 ? s[(n - 1) / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]); }

// ── 上傳精靈 ──
const COLS = ["up-time", "up-r1", "up-r2", "up-sig", "up-group", "up-station"];
function guess(header, re) { const i = header.findIndex((h) => re.test(h)); return i; }
async function onFile(ev) {
  const f = ev.target.files && ev.target.files[0];
  if (!f) return;
  const text = await f.text();
  const tab = parseTable(text);
  if (!tab.rows.length) { $("#up-report").innerHTML = `<p class="err">${T("讀不到任何資料列。", "No data rows found.")}</p>`; return; }
  state.upload = { name: f.name, table: tab };
  const opt = (i, h) => `<option value="${i}">${esc(h)}</option>`;
  const none = `<option value="-1">${T("（不用）", "(none)")}</option>`;
  for (const s of COLS) {
    const optional = ["up-sig", "up-group", "up-station"].includes(s) || s === "up-r2";
    $(`#${s}`).innerHTML = (optional ? none : "") + tab.header.map((h, i) => opt(i, h)).join("");
  }
  const H = tab.header.map((h) => h.toLowerCase());
  const set = (s, i) => { if (i >= 0) $(`#${s}`).value = String(i); };
  set("up-time", guess(H, /^(year|yr|jd|mjd|date|time|epoch|t)$|year|jd|date|時間|年/));
  const ra = guess(H, /ra|alpha|lam|lon|黃經|赤經/), de = guess(H, /dec|delta|beta|lat|黃緯|赤緯/);
  const res = guess(H, /res|o-c|omc|o_c|殘差|range/);
  set("up-r1", res >= 0 ? res : ra >= 0 ? ra : Math.min(1, tab.header.length - 1));
  set("up-r2", de);
  set("up-sig", guess(H, /sig|err|unc|誤差/));
  set("up-group", guess(H, /group|era|file|set|spacecraft|組/));
  set("up-station", guess(H, /obs|station|site|stn|測站/));
  const tcol = H[+$("#up-time").value] || "";
  $("#up-tunit").value = /mjd/.test(tcol) ? "mjd" : /jd/.test(tcol) ? "jd" : /date|iso/.test(tcol) ? "iso" : "year";
  if (ra >= 0 && de >= 0 && res < 0) $("#up-kind").value = "astrometry";
  $("#up-name").value = f.name.replace(/\.[^.]+$/, "").slice(0, 40);
  $("#up-form").hidden = false;
  renderUnits(); syncGiven();
  $("#up-report").innerHTML = `<p class="muted">${T(`讀到 ${tab.rows.length} 列、${tab.header.length} 欄。確認欄位對應後按「建立節點」。`, `Read ${tab.rows.length} rows, ${tab.header.length} columns. Check the column mapping, then press Build node.`)}</p>`;
}
function renderUnits() {
  const astro = $("#up-kind").value === "astrometry";
  document.querySelectorAll(".astro-only").forEach((el) => { el.hidden = !astro; });
  const u = $("#up-unit"), cur = u.value;
  u.innerHTML = astro
    ? `<option value="as-eq">${T("角秒：赤經 Δα·cosδ、赤緯 Δδ", "arcsec: RA Δα·cosδ, Dec Δδ")}</option><option value="as-ecl">${T("角秒：黃經 Δλ·cosβ、黃緯 Δβ", "arcsec: ecl. lon Δλ·cosβ, lat Δβ")}</option><option value="km-ecl">${T("km：黃經方向、黃緯方向", "km: along ecl. longitude, latitude")}</option>`
    : `<option value="m">${T("公尺（單程距離）", "metres (one-way range)")}</option><option value="km">km</option>`;
  if ([...u.options].some((o) => o.value === cur)) u.value = cur;
  $("#up-r1-label").textContent = astro ? T("第一個殘差欄（赤經或黃經方向）", "First residual column (RA or longitude)") : T("殘差欄", "Residual column");
}
function syncGiven() {
  const has = +$("#up-sig").value >= 0, g = $("#up-given");
  g.disabled = !has;
  if (!has) g.checked = false;
}
function buildUpload() {
  const up = state.upload;
  if (!up) return;
  const kind = $("#up-kind").value, body = $("#up-body").value, unit = $("#up-unit").value, tunit = $("#up-tunit").value;
  const ci = (s) => +$(`#${s}`).value;
  const [it, i1, i2, is, ig, ist] = COLS.map(ci);
  if (kind === "astrometry" && i2 < 0) { $("#up-report").innerHTML = `<p class="err">${T("天文定位要兩個殘差欄。", "Astrometry needs two residual columns.")}</p>`; return; }
  const pts = [];
  let skipped = 0;
  for (const r of up.table.rows) {
    const tm = timeOf(r[it], tunit);
    const v1 = Number(r[i1]), v2 = kind === "astrometry" ? Number(r[i2]) : 0, sg = is >= 0 ? Number(r[is]) : NaN;
    if (!tm || !Number.isFinite(v1) || !Number.isFinite(v2)) { skipped++; continue; }
    const group = ig >= 0 ? String(r[ig] ?? "") : "all", station = ist >= 0 ? String(r[ist] ?? "") : null;
    if (kind === "ranging") {
      const k = unit === "km" ? 1000 : 1;
      pts.push({ year: tm.year, jd: tm.jd, group, station, clean: [v1 * k], val: [v1 * k], sigma: Number.isFinite(sg) ? sg * k : undefined });
    } else {
      const conv = arcsecToKm(body, tm.year, v1, v2, unit === "as-eq" ? "equatorial" : "ecliptic");
      const val = unit === "km-ecl" ? [v1, v2] : [conv.lam_km, conv.beta_km];
      const sk = unit === "km-ecl" ? sg : sg * ARCSEC * conv.dist_km;
      pts.push({ year: tm.year, jd: tm.jd, group, station, clean: [v1, v2], val, dist_km: conv.dist_km, sigma: Number.isFinite(sk) ? sk : undefined });
    }
  }
  const n = Object.keys(state.uploads).length + 1;
  const name = ($("#up-name").value || up.name).trim() || `upload ${n}`;
  const id = `upload_${n}`;
  try {
    const t0 = performance.now();
    const errors = $("#up-given").checked && is >= 0 ? "given" : "reestimate";
    const r = buildUploadedNode({ id, kind, body, label: { zh: `上傳：${name}`, en: `Upload: ${name}`, cite: T(`使用者上傳（${up.name}）`, `user upload (${up.name})`) }, points: pts, errors });
    r.report.skipped_rows = skipped;
    r.report.ms = performance.now() - t0;
    state.uploads[id] = { ...r, source: { file: up.name, kind, body, unit, time_unit: tunit, errors, columns: Object.fromEntries(COLS.map((s, k) => [s, [it, i1, i2, is, ig, ist][k] >= 0 ? up.table.header[[it, i1, i2, is, ig, ist][k]] : null])) } };
    state.payload.nodes[id] = r.spec;
    Promise.all(workers.map((w) => call(w, { type: "addNode", spec: r.spec }))).then(() => {
      state.selected.add(id); renderInputs(); markStale(); renderUploadReport(id);
    }).catch((e) => { $("#up-report").innerHTML = `<p class="err">${esc(e.message.split("\n")[0])}</p>`; });
  } catch (e) {
    $("#up-report").innerHTML = `<p class="err">${T("建不起來", "Could not build")}：${esc(e.message.split("\n")[0])}</p>`;
  }
}
// 剔除規則的說明（段內剔除：只和前後幾天內同組的點比，平滑的訊號不會被剔；孤立的整段偏移不剔，交給系統差吸收）
function cleanNote(rp, lang) {
  const c = rp.clean;
  if (!c) return "";
  if (c.rule === "raw") return lang === "zh"
    ? `（整組規則：每點和同組所有點的中位數比，偏離超過 ${c.k} 倍穩健離散的剔除）`
    : ` (whole-group rule: each point is compared with the median of its group; points beyond ${c.k}× the robust scatter are removed)`;
  return lang === "zh"
    ? `（段內規則：每點只和前後 ${c.window_days} 天內同組的點比，平滑的訊號不會被剔；前後沒有夠多點可比的 ${c.unjudged} 點不判、留下）`
    : ` (within-segment rule: each point is compared only with same-group points within ±${c.window_days} days, so a smooth signal is never removed; ${c.unjudged} points without enough neighbours are kept unjudged)`;
}
function renderUploadReport(idArg) {
  const ids = Object.keys(state.uploads);
  const id = idArg || ids[ids.length - 1];
  const u = id && state.uploads[id];
  if (!u) return;
  const rp = u.report, nz = u.noise, unit = rp.unit;
  const pr = (x) => (Number.isFinite(x) ? x.toPrecision(4) : "—");
  const gr = rp.groups.map((g, j) => `<tr><td>${esc(g)}</td><td>${nz ? pr(nz.sigma_w[j]) : "—"}</td><td>${nz ? pr(nz.sigma_sys[j]) : "—"}</td></tr>`).join("");
  const sysName = u.spec.kind === "ranging" ? T("格間系統差 σ_a", "between-bin σ_a") : T("夜間系統差 σ_n", "night-to-night σ_n");
  $("#up-report").innerHTML = T(`<p><b>已建立：${esc(labelOf(id))}</b>（已勾選）。${rp.n_points} 點；略過 ${rp.skipped_rows} 列（時間或數值讀不到）；剔除離群 ${rp.rejected} 點${cleanNote(rp, "zh")}；${u.spec.kind === "ranging" ? `有資料的月 ${rp.bins_with_data}` : `${rp.n_nights} 晚、有資料的季 ${rp.quarters_with_data}`}／${rp.n_epochs} 格（${rp.arc0.toFixed(2)} 起）。</p>`,
    `<p><b>Built: ${esc(labelOf(id))}</b> (selected). ${rp.n_points} points; ${rp.skipped_rows} rows skipped (unreadable time or value); ${rp.rejected} outliers removed${cleanNote(rp, "en")}; ${u.spec.kind === "ranging" ? `${rp.bins_with_data} months with data` : `${rp.n_nights} nights, ${rp.quarters_with_data} quarters with data`} of ${rp.n_epochs} bins (from ${rp.arc0.toFixed(2)}).</p>`) +
    (rp.errors === "given" ? `<p class="muted small">${T("下表是重估的值，只供比較；節點用的是你的誤差欄。", "The table shows re-estimated values for comparison only; the node uses your error column.")}</p>` : "") +
    `<div class="table-wrap"><table class="summary small"><thead><tr><th>${T("組", "Group")}</th><th>${T("組內 σ_w", "within σ_w")}（${unit}）</th><th>${sysName}（${unit}）</th></tr></thead><tbody>${gr}</tbody></table></div>` +
    `<p class="muted">${uploadTrustLine(id, u)}${u.source.unit && u.source.unit.startsWith("as") ? T(" 角秒換成 km 用 App 內建的克卜勒軌道（和 DE440 比，橫向位移差中位數 0.04%、最大 0.3%）。", " Arcseconds are converted to km with the App's Kepler orbits (vs DE440: median 0.04%, max 0.3% difference).") : ""}</p>`;
}

// ── 下一步：觀測建議、今晚的位置 ──
function renderCandidates() {
  const el = $("#cand-list");
  const prev = Object.fromEntries([...el.querySelectorAll("input[data-sig]")].map((x) => [x.dataset.sig, x.value]));
  const prevOn = Object.fromEntries([...el.querySelectorAll("input[data-on]")].map((x) => [x.dataset.on, x.checked]));
  el.innerHTML = CANDIDATES.map((c) => `<div class="cand"><label><input type="checkbox" data-on="${c.key}" ${prevOn[c.key] === false ? "" : "checked"}> ${esc(c.label[state.lang] || c.label.zh)}</label>
    <label class="sig">σ <input type="number" data-sig="${c.key}" min="0" step="any" value="${prev[c.key] ?? c.sigma}"> ${c.unit === "m" ? T("公尺／格", "m per bin") : T("角秒／格", "arcsec per bin")}</label>
    <span class="muted">${esc(c.note[state.lang] || c.note.zh)}</span></div>`).join("");
}
async function runEig() {
  const R = state.view, base = state.results[R] && state.results[R][8];
  if (!base) return;
  const on = CANDIDATES.filter((c) => $(`input[data-on="${c.key}"]`).checked).map((c) => ({ ...c, sigma: Number($(`input[data-sig="${c.key}"]`).value) || c.sigma }));
  if (!on.length) return;
  $("#eig-run").disabled = true;
  $("#eig-out").innerHTML = `<p class="muted">${T("計算中（每個候選一個背景執行緒）…", "Computing (one background thread per candidate)…")}</p>`;
  try {
    const t0 = performance.now();
    const hyps = [], b = [], c = [];
    for (const row of base.rows) for (const e of row.per) { hyps.push({ lam: row.lam, beta: row.beta, psi: e.psi, radius: R }); b.push(e.b); c.push(e.c); }
    const masses = massGrid(state.payload.consts, R, 24);
    const { L, H } = currentPosterior(Float64Array.from(b), Float64Array.from(c), masses);
    const D = 300, seed = 2026;
    const truths = drawTruths(L, masses.length, D, seed);
    const res = await Promise.all(on.map((cand, k) => call(workers[k % workers.length], { type: "eig", cand, hyps, L0: L, H0: H, masses, truths, seed })));
    const rows = res.map((r, k) => ({ ...r.result, cand: on[k] })).sort((x, y) => y.eig - x.eig);
    for (let i = 0; i + 1 < rows.length; i++) rows[i].gap = pairedSE(rows[i].per, rows[i + 1].per);
    state.eig = { R, K: hyps.length, NM: masses.length, masses: [masses[0], masses[masses.length - 1]], H0: H, draws: D, seed, ms: performance.now() - t0,
      rows: rows.map(({ per, ...x }) => x) };
    $("#exp-eig").disabled = false;
    renderEig();
  } catch (e) { $("#eig-out").innerHTML = `<p class="err">${esc(e.message.split("\n")[0])}</p>`; }
  finally { $("#eig-run").disabled = false; }
}
function renderEig() {
  const E = state.eig;
  if (!E) return;
  const rows = E.rows.map((r, i) => `<tr><td>${i + 1}</td><td class="left">${esc(r.cand.label[state.lang] || r.cand.label.zh)}</td><td>${r.cand.sigma} ${r.cand.unit === "m" ? T("m", "m") : "″"}</td><td>${Math.abs(r.eig) < 5e-5 && r.se < 5e-5 ? "≈ 0" : `${r.eig.toFixed(4)} ± ${r.se.toFixed(4)}`}</td><td>${r.gap ? `${r.gap.diff.toFixed(4)} ± ${r.gap.se.toFixed(4)}` : "—"}</td></tr>`).join("");
  const g = E.rows[0] && E.rows[0].gap;
  const verdict = !g ? "" : g.diff > 2 * g.se ? T(`第一名明顯較好（差 ${(g.diff / g.se).toFixed(1)} 個標準誤）。`, `The top candidate is clearly better (${(g.diff / g.se).toFixed(1)} standard errors).`)
    : T("前兩名在抽樣誤差內分不出高下。", "The top two are not separable within the sampling error.");
  $("#eig-out").innerHTML = `<div class="table-wrap"><table class="summary small"><thead><tr><th>#</th><th class="left">${T("候選觀測", "Candidate")}</th><th>σ</th><th>${T("期望資訊增益（nats）", "Expected information gain (nats)")}</th><th>${T("比下一名多（成對）", "Ahead of next (paired)")}</th></tr></thead><tbody>${rows}</tbody></table></div>
    <p>${verdict}</p>
    <p class="muted">${T(`距離 ${E.R} AU；假說 ${E.K} 個方向×運動方向 × ${E.NM} 個質量（${E.masses[0].toPrecision(2)}–${E.masses[1].toPrecision(2)} 地球質量，同潮汐強度）；先驗＝目前資料，熵 ${E.H0.toFixed(2)} nats；${E.draws} 次抽樣、各候選用同一組亂數；${(E.ms / 1000).toFixed(1)} s。前提：這個距離、這個質量範圍內有一個攝動體。短弧的定位（例如四年）幾乎不給資訊，因為訊號會被軌道初值吸收。${ringFitted() ? "古柏帶環一起估時，這裡的候選觀測沒有扣環，增益稍微樂觀。" : ""}`,
      `Distance ${E.R} AU; hypotheses: ${E.K} direction×motion cells × ${E.NM} masses (${E.masses[0].toPrecision(2)}–${E.masses[1].toPrecision(2)} Earth masses, same tidal strength); prior = current data, entropy ${E.H0.toFixed(2)} nats; ${E.draws} draws, common random numbers across candidates; ${(E.ms / 1000).toFixed(1)} s. Assumes one perturber within this distance and mass range. Short-arc astrometry (e.g. four years) gives almost no information: the signal is absorbed by the orbital elements.${ringFitted() ? " With the Kuiper-belt ring fitted, the candidates here do not remove the ring, so the gains are slightly optimistic." : ""}`)}</p>`;
}
function skyTargets() {
  const R = state.view, f = R && finest(R);
  if (!f) return [];
  const ro = state.readouts[`${R}_${f.nside}`];
  if (ro && ro.detected && ro.primary) {
    const t = [{ name: T("最可能方向", "Most likely direction"), lam: ro.primary.lam, beta: ro.primary.beta }];
    if (ro.mirror && ro.mirror.alive) t.push({ name: T("黃道鏡像", "Ecliptic mirror"), lam: ro.mirror.lam, beta: ro.mirror.beta });
    if (ro.antipode && ro.antipode.alive) t.push({ name: T("對蹠", "Antipode"), lam: ro.antipode.lam, beta: ro.antipode.beta });
    if (ro.other) t.push({ name: T("另一區", "Other region"), lam: ro.other.lam, beta: ro.other.beta });
    return t;
  }
  const order = f.summary.loose.map((m, p) => [m, p]).filter(([m]) => m !== null && Number.isFinite(m)).sort((a, b) => b[0] - a[0]);
  const out = [];
  for (const [m, p] of order) {
    const r = f.rows[p];
    if (out.every((o) => angleDeg(o.lam, o.beta, r.lam, r.beta) >= 20)) out.push({ name: T(`上限最鬆第 ${out.length + 1}（${fmt(m)}）`, `Loosest #${out.length + 1} (${fmt(m)})`), lam: r.lam, beta: r.beta });
    if (out.length >= 5) break;
  }
  return out;
}
function runSky() {
  const lat = Number($("#lat").value), lon = Number($("#lon").value);
  if (!Number.isFinite(lat) || !Number.isFinite(lon)) return;
  const targets = skyTargets();
  const jd0 = jdOfDate(new Date());
  state.sky = { lat, lon, from: new Date().toISOString(), detected: !!state.detected, R: state.view, ...nightPlan(targets, lat, lon, jd0, 24, 10) };
  renderSky();
}
function renderSky() {
  const S = state.sky, el = $("#sky-out");
  if (!S) return;
  const tf = (jd) => (jd === null ? "—" : new Date((jd - 2440587.5) * 86400000).toLocaleTimeString(state.lang === "en" ? "en" : "zh-TW", { hour: "2-digit", minute: "2-digit" }));
  const rows = S.targets.map((t, k) => {
    const eq = S.eq[k];
    return `<tr><td class="left">${esc(t.name)}</td><td>${t.lam.toFixed(0)}°, ${t.beta.toFixed(0)}°</td><td>${(eq.ra / 15).toFixed(1)}h, ${eq.dec.toFixed(0)}°</td><td>${t.bestJd === null ? "—" : `${t.bestAlt.toFixed(0)}°`}</td><td>${tf(t.bestJd)}</td><td>${t.hoursAbove30.toFixed(1)}</td></tr>`;
  }).join("");
  const head = S.detected ? T("可信區域（最可能方向，以及沒被排除的鏡像、對蹠、另一區）", "Credible region (most likely direction, plus any mirror, antipode or other region not excluded)")
    : T("沒偵測，沒有可信區域；改列這個距離上限最鬆的方向（最可能還藏得住東西的地方）", "No detection, so no credible region; listing the directions with the loosest limits at this distance (where something could still hide)");
  el.innerHTML = `<p>${head}${T(`；接下來 24 小時，天黑（太陽低於 −12°）共 ${S.darkHours.toFixed(1)} 小時。`, `; in the next 24 hours there are ${S.darkHours.toFixed(1)} dark hours (Sun below −12°).`)}</p>
    <div class="table-wrap"><table class="summary small"><thead><tr><th class="left">${T("目標", "Target")}</th><th>${T("黃經、黃緯", "Ecl. lon, lat")}</th><th>${T("赤經、赤緯", "RA, Dec")}</th><th>${T("天黑時最高仰角", "Max altitude in the dark")}</th><th>${T("時刻", "Time")}</th><th>${T("仰角 > 30° 的時數", "Hours above 30°")}</th></tr></thead><tbody>${rows}</tbody></table></div>
    <p class="muted">${T(`緯度 ${S.lat}°、經度 ${S.lon}°；時刻是這台裝置的當地時間。`, `Latitude ${S.lat}°, longitude ${S.lon}°; times are this device's local time.`)}</p>`;
}
function useLocation() {
  if (!navigator.geolocation) { $("#sky-out").innerHTML = `<p class="err">${T("這個瀏覽器不能取位置，請手動輸入。", "This browser cannot provide a location; enter it manually.")}</p>`; return; }
  navigator.geolocation.getCurrentPosition((p) => {
    $("#lat").value = p.coords.latitude.toFixed(2); $("#lon").value = p.coords.longitude.toFixed(2);
    if (state.settings) runSky();
  }, () => { $("#sky-out").innerHTML = `<p class="err">${T("取不到位置（要 https 或本機網址，且要允許），請手動輸入。", "Could not get a location (needs https or localhost, and permission); enter it manually.")}</p>`; },
  { enableHighAccuracy: false, timeout: 10000, maximumAge: 600000 });
}

// ── 匯出 ──
function download(name, blob) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
function stamp() { return new Date().toISOString().replace(/[:.]/g, "-").slice(0, 19); }
function csvVal(m) { return m === null || m === undefined ? "excluded" : Number.isFinite(m) ? m.toPrecision(6) : "inf"; }
function csvText(s) { return /[",\n]/.test(s) ? `"${String(s).replace(/"/g, '""')}"` : String(s); }
function exportCsv() {
  const lines = ["R_AU,nside,pix,ecl_lon_deg,ecl_lat_deg,m_up_psi_m45,m_up_psi_0,m_up_psi_p45,m_up_loosest,loosest_over_R3,deciding_set,deciding_share,blind_cos2"];
  for (const R of Object.keys(state.results).map(Number).sort((a, b) => a - b)) {
    const f = finest(R);
    f.rows.forEach((r, p) => {
      const lo = f.summary.loose[p], e = entryOf(r);
      lines.push([R, f.nside, p, r.lam.toFixed(4), r.beta.toFixed(4), ...r.per.map((x) => csvVal(x.m_up)), csvVal(lo), lo === null ? "excluded" : Number.isFinite(lo) ? (lo / R ** 3).toPrecision(6) : "inf",
        csvText(state.settings.nodes[e.dom ?? 0]), (e.domShare ?? 0).toFixed(4), ringFitted() ? "" : (e.ring ?? 0).toFixed(4)].join(","));
    });
  }
  download(`gravity_survey_${stamp()}.csv`, new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
}
// 物理強化 1d：各組資料各自估的環質量與「共用一份」的一致性 e 值（白雜訊版；04_物理強化.md 1d）
function ringCheckHtml(c) {
  if (!c) return "";
  if (c.error) return T(`<br>各組資料各自估的環質量算不出來（${esc(c.error)}）。`, `<br>Could not fit one ring mass per data set (${esc(c.error)}).`);
  const list = c.sets.map((q) => `${esc(labelOf(q.set))} ${q.mass.toExponential(2)} ± ${q.sigma.toExponential(2)}`).join(T("；", "; "));
  if (c.sets.length < 2) return T(`<br>只有一組資料，不用檢查各組是否一致。`, `<br>Only one data set: no consistency check needed.`);
  const E = Math.exp(c.logE), Es = E < 10 ? E.toPrecision(2) : E < 1e4 ? String(Math.round(E)) : E.toExponential(1), bad = c.logE >= Math.log(100);
  return T(`<br>各組資料各自估（每組一個環質量）：${list}。一致性（「全部資料共用一個環質量」的 e 值，假設殘差是白雜訊）：E ＝ ${Es}（χ² ${c.chi2.toFixed(2)}，自由度 ${c.df}）。` +
      (bad ? `<b>白雜訊下各組要的環質量不同（E ≥ 100）</b>，但還不能下結論：殘差有短程相關時這個證據會變弱（內建資料照上游估的相關重算，都沒有到 100）；也可能是某一組殘差有系統誤差。如果真的不同，這裡共用一份環的上限偏樂觀。` : "沒有證據說各組要的環質量不同（E ≥ 100 才算）。"),
    `<br>One ring mass per data set: ${list}. Consistency (e-value against "all data sets share one ring mass", assuming white-noise residuals): E = ${Es} (χ² ${c.chi2.toFixed(2)}, ${c.df} d.o.f.). ` +
      (bad ? `<b>Under white noise the data sets want different ring masses (E ≥ 100)</b>, but this is not conclusive: short-range correlated residuals weaken the evidence (recomputed with the upstream correlation estimates, none of the built-in combinations reaches 100), and one data set may have systematic errors. If they really differ, the limits here (one shared ring) are optimistic.` : "No evidence that the data sets want different ring masses (that needs E ≥ 100)."));
}
function exportJson() {
  const out = { app: "重力巡天 Gravity Survey", version: VERSION, created: new Date().toISOString(), language: state.lang, settings: state.settings,
    evidence: { logQ: state.logQ, detected: state.detected, threshold: Math.log(100), alpha: 0.01 },
    trust: { sign_flip_null_arm: state.flip }, kuiper_ring_fit: state.ringFit,
    uploads: Object.fromEntries(Object.entries(state.uploads).map(([id, u]) => [id, { source: u.source, noise: u.noise, estimate: u.estimate,
      report: { ...u.report, per_bin: undefined }, node: u.spec }])),
    setup_ms: state.setupMs, radii: {}, last_direction: state.detail, observation_ranking: state.eig, tonight: state.sky,
    goodness_of_fit: state.gof, custom_radii: state.customRadii };
  for (const R of Object.keys(state.results).map(Number)) {
    out.radii[R] = {};
    for (const [ns, v] of Object.entries(state.results[R])) {
      const { loose, ...sum } = v.summary;
      out.radii[R][ns] = { seconds: v.seconds, summary: sum, readout: state.readouts[`${R}_${ns}`] || null,
        m_up_loosest: loose.map((m) => (Number.isFinite(m) ? +m.toPrecision(6) : m === null ? "excluded" : "inf")),
        deciding_set_index: v.rows.map((r) => entryOf(r).dom ?? 0), blind_cos2: ringFitted() ? null : v.rows.map((r) => +(entryOf(r).ring ?? 0).toFixed(4)) };
    }
  }
  download(`gravity_survey_${stamp()}.json`, new Blob([JSON.stringify(out, null, 1)], { type: "application/json" }));
}
function exportPng() { $("#map").toBlob((b) => download(`gravity_survey_${state.view}AU_${state.layer}_${stamp()}.png`, b), "image/png"); }
function exportCurve() {
  const d = state.detail; if (!d) return;
  const lines = [`# ecl_lon_deg=${d.lam.toFixed(4)} ecl_lat_deg=${d.beta.toFixed(4)} nodes=${state.settings.nodes.join("|")}${ringFitted() ? " kuiper_ring=fitted_shared_44AU" : ""}`, "R_AU,m_up_99,m_up_over_R3,psi_deg,blind_cos2,exact_nodes"];
  for (const c of d.curve) lines.push([c.R, csvVal(c.excludedAll ? null : c.m_up), Number.isFinite(c.m_up) && !c.excludedAll ? (c.m_up / c.R ** 3).toPrecision(6) : "", c.psi, ringFitted() ? "" : c.ring.toFixed(4), c.exact].join(","));
  download(`gravity_survey_curve_${stamp()}.csv`, new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
}
function exportEig() {
  const E = state.eig; if (!E) return;
  const lines = [`# R_AU=${E.R} hypotheses=${E.K}x${E.NM} prior_entropy_nats=${E.H0.toFixed(6)} draws=${E.draws} seed=${E.seed}`, "rank,candidate,sigma,unit,eig_nats,mc_se,ahead_of_next,ahead_se"];
  E.rows.forEach((r, i) => lines.push([i + 1, r.cand.key, r.cand.sigma, r.cand.unit, r.eig.toPrecision(6), r.se.toPrecision(3), r.gap ? r.gap.diff.toPrecision(6) : "", r.gap ? r.gap.se.toPrecision(3) : ""].join(",")));
  download(`gravity_survey_observations_${stamp()}.csv`, new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
}

// ── 啟動 ──
async function main() {
  state.payload = await (await fetch(DATA_URL)).json();
  state.selected = new Set(state.payload.variants.J);
  applyLang();
  document.querySelectorAll("[data-preset]").forEach((b) => b.addEventListener("click", () => {
    state.selected = new Set(state.payload.variants[b.dataset.preset]);
    renderInputs(); markStale();
  }));
  document.querySelectorAll("[data-layer]").forEach((b) => b.addEventListener("click", () => {
    state.layer = b.dataset.layer;
    document.querySelectorAll("[data-layer]").forEach((x) => x.setAttribute("aria-selected", String(x === b)));
    drawMap();
  }));
  setStatus(`啟動 ${NW} 個背景執行緒…`, `Starting ${NW} background threads…`);
  // 物理強化 1c：選項照程式的狀態勾（瀏覽器重新載入時可能自己還原表單）
  $(`input[name=earth][value="${Object.keys(EARTH_RADIO).find((k) => EARTH_RADIO[k] === state.earth)}"]`).checked = true;
  $(`input[name=ring][value="${state.ring ? "1" : "0"}"]`).checked = true;
  const ms = await initPool();
  state.initMs = ms;
  setStatus(`就緒（${NW} 個背景執行緒，載入 ${(ms / 1000).toFixed(1)} s）。勾好資料與距離後按「計算」。`, `Ready (${NW} background threads, loaded in ${(ms / 1000).toFixed(1)} s). Choose data and distances, then press Compute.`);
  $("#run").addEventListener("click", run);
  $("#map").addEventListener("click", (ev) => probeAt(ev, true));
  $("#map").addEventListener("pointermove", (ev) => { if (ev.pointerType === "mouse") probeAt(ev, false); });
  $("#exp-csv").addEventListener("click", exportCsv);
  $("#exp-json").addEventListener("click", exportJson);
  $("#exp-png").addEventListener("click", exportPng);
  $("#exp-curve").addEventListener("click", exportCurve);
  $("#exp-eig").addEventListener("click", exportEig);
  $("#up-file").addEventListener("change", onFile);
  $("#up-kind").addEventListener("change", renderUnits);
  $("#up-build").addEventListener("click", buildUpload);
  $("#up-sig").addEventListener("change", syncGiven);
  $("#r-add").addEventListener("click", addCustomRadius);
  document.querySelectorAll("input[name=earth]").forEach((r) => r.addEventListener("change", setEarth));
  document.querySelectorAll("input[name=ring]").forEach((r) => r.addEventListener("change", setRing));
  $("#r-custom").addEventListener("keydown", (ev) => { if (ev.key === "Enter") addCustomRadius(); });
  $("#eig-run").addEventListener("click", runEig);
  $("#sky-run").addEventListener("click", runSky);
  $("#geo").addEventListener("click", useLocation);
  $("#lang").addEventListener("click", () => { state.lang = state.lang === "en" ? "zh" : "en"; try { localStorage.setItem("gs-lang", state.lang); } catch { /* 私密模式 */ } applyLang(); });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", drawMap);
  if ("serviceWorker" in navigator) navigator.serviceWorker.register("sw.js").catch(() => {});
  window.__gs = state;          // 給量測用（瀏覽器主控台）
  if (new URLSearchParams(location.search).has("v5")) runV5();
}

// ── V5：手機實機速度（網址加 ?v5 自動跑固定的量測，跑完回傳給 tools/serve_lan.py） ──
async function runV5() {
  state.selected = new Set(state.payload.variants.J);
  state.radii = new Set(RADII);
  const r16 = document.querySelector("input[name=res][value='16']");
  if (r16) r16.checked = true;
  renderInputs();
  let hidden = 0;
  const onVis = () => { if (document.visibilityState === "hidden") hidden++; };
  document.addEventListener("visibilitychange", onVis);
  const t0 = performance.now();
  await run();
  const wallMs = performance.now() - t0;
  document.removeEventListener("visibilitychange", onVis);
  const runs = Object.values(state.results).flatMap((x) => Object.entries(x).map(([ns, v]) => ({
    R: v.summary.R, nside: +ns, directions: npix(+ns), seconds: v.seconds, exactShare: v.summary.exactShare,
    min: v.summary.min, median: v.summary.median, max: v.summary.max })));
  const rep = { kind: "v5_phone_speed", version: VERSION, when: new Date().toISOString(), userAgent: navigator.userAgent,
    cores: navigator.hardwareConcurrency ?? null, deviceMemoryGB: navigator.deviceMemory ?? null, workers: NW,
    screen: [screen.width, screen.height, devicePixelRatio], initMs: state.initMs, setupMs: state.setupMs, wallMs,
    hiddenDuringRun: hidden, logQ: state.logQ, detected: state.detected, runs, complete: runs.length === 2 * RADII.length };
  const base = $("#status").textContent;
  try {
    const res = await fetch("v5-report", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(rep) });
    $("#status").textContent = `${base} ${res.ok ? T("V5 結果已傳回電腦。", "V5 result sent to the computer.") : T(`V5 結果沒傳回（伺服器回 ${res.status}）。`, `V5 result not sent (server returned ${res.status}).`)}`;
  } catch (e) {
    $("#status").textContent = `${base} ${T("V5 結果沒傳回", "V5 result not sent")}（${e.message}）。`;
  }
}
main();
