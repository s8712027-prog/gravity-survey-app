// 巡天：選資料 → 分子（log Q）固定 → 對每個假說（方向、距離、軌道方向）算 b、c → 99% 質量上限、剖面似然比 → 讀出。
// 每個節點：適用條件內用遠場基底，否則用精確算子（engine/basis.js 的條件，V4 量過）。
import { buildNodes, ObsNode } from "./nodes.js";
import { NodeBasis } from "./basis.js";
import { catalog, fleetOf, pix2ang, npix, twins, angleDeg } from "./geometry.js";
import { Fleet } from "./kepler.js";
import { logQ, limitLevel, upperLimit, profile, logBinIntegrals } from "./evidence.js";
import { wlsResidual } from "./upload.js";

export const DEFAULT_PSIS = [-45, 0, 45];
export const RING_RADII = [39.4, 44.0, 47.8];        // INPOP 的 3:2、一般古柏帶、2:1（mech_r2_ring_degeneracy.RING_R）
const RING_BODIES = 72;

// 同一方向幾個運動方向裡最鬆的（天空圖用的那一個）：有上限取最大；全排除的排在最後
export function loosest(ev) {
  let w = ev[0];
  for (const e of ev) {
    const a = e.excludedAll ? -Infinity : (e.m_up ?? Infinity), b0 = w.excludedAll ? -Infinity : (w.m_up ?? Infinity);
    if (a > b0) w = e;
  }
  return w;
}
function mulberry32(a) {
  return () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
function hashSeed(seed, id) { let h = 2166136261 ^ seed; for (const ch of id) { h ^= ch.charCodeAt(0); h = Math.imul(h, 16777619); } return h >>> 0; }

export class Survey {
  constructor(payload) {
    this.payload = payload;
    this.consts = payload.consts;
    this.nodes = buildNodes(payload);
    this.bases = {};
    this.catStats = {};
    this.rings = {};
    this.fits = {};
    this.cat = catalog();
  }

  basis(id) { return this.bases[id] || (this.bases[id] = new NodeBasis(this.nodes[id])); }

  // 上傳的節點（主畫面的精靈建好表之後送來）：同 id 就換掉，快取一起清
  addNode(spec) {
    this.payload.nodes[spec.id] = spec;
    this.nodes[spec.id] = new ObsNode(spec, this.consts);
    delete this.bases[spec.id];
    delete this.catStats[spec.id];
    delete this.rings[spec.id];
    delete this.fits[spec.id];
    return { id: spec.id, f: this.nodes[spec.id].f, nUsed: this.nodes[spec.id].nUsed };
  }

  // 目錄 72 方向（50 AU）的統計量：分子用（新息平均 M 也留著，翻號空臂重算 b 用）
  catalogStats(id) {
    if (this.catStats[id]) return this.catStats[id];
    const nd = this.nodes[id], b = new Float64Array(72), c = new Float64Array(72), M = [];
    this.cat.forEach((g, i) => {
      const st = nd.stats(new Fleet({ mass: 1.0, radius: 50.0, inc: g.inc, node: g.node, u: g.u, epoch: 2026.0 }));
      b[i] = st.b; c[i] = st.c; M.push(st.M);
    });
    return (this.catStats[id] = { b, c, M });
  }

  // 一組節點的分子與上限水準（不改目前的選擇）
  levelOf(ids) {
    const B = new Float64Array(72), C = new Float64Array(72);
    let F = 0;
    for (const id of ids) {
      const s = this.catalogStats(id);
      for (let g = 0; g < 72; g++) { B[g] += s.b[g]; C[g] += s.c[g]; }
      F += this.nodes[id].f;
    }
    const lq = logQ(B, C, F, this.consts);
    return { logQ: lq, lim: limitLevel(lq, this.consts), detected: lq >= this.consts.THR };
  }

  select(ids) {
    this.ids = [...ids];
    const r = this.levelOf(this.ids);
    this.logQ = r.logQ; this.lim = r.lim; this.detected = r.detected;
    for (const id of this.ids) this.ringStats(id);
    return r;
  }

  // 盲區（R2 之後的環簡併檢查，tests/mech_r2_ring_degeneracy.py）：黃道面上三個環（39.4、44.0、47.8 AU，各 72 顆等質量點）
  // 的新息平均欄；基底節點另存「基底欄 × 環欄」的交叉向量，假說的交叉項只要 93 次乘加。
  ringStats(id) {
    if (this.rings[id]) return this.rings[id];
    const nd = this.nodes[id], n = nd.nRows, used = nd.op.used, invS = nd.invS;
    const MR = RING_RADII.map((R) => {
      const S = new Float64Array(n);
      for (let k = 0; k < RING_BODIES; k++) {
        const sg = nd.signal(new Fleet({ mass: 1.0 / RING_BODIES, radius: R, inc: 0.0, node: 0.0, u: 360.0 * k / RING_BODIES, epoch: 2026.0 }));
        for (let r = 0; r < n; r++) S[r] += sg[r];
      }
      return nd.op.apply(S);
    });
    const Cr = MR.map((M) => { let c = 0; for (let r = 0; r < n; r++) if (used[r]) c += M[r] * M[r] * invS[r]; return c; });
    const B = this.basis(id), NB = B.u.length;
    const xb = MR.map((M) => {
      const v = new Float64Array(NB);
      for (let j = 0; j < NB; j++) { let s = 0; for (let r = 0; r < n; r++) if (used[r]) s += B.Mb[j * n + r] * invS[r] * M[r]; v[j] = s; }
      return v;
    });
    return (this.rings[id] = { MR, Cr, xb });
  }

  // 一個假說的 b、c（各節點加總）、每個節點的 b、c、與三個環的交叉項；並記哪些節點用基底
  stats(h, ids = this.ids) {
    const fl = fleetOf(h);
    let b = 0, c = 0;
    const used = {}, per = [], X = [0, 0, 0];
    for (const id of ids) {
      const B = this.basis(id), rg = this.rings[id];
      let st;
      if (B.applicable(fl)) {
        st = B.stats(fl); used[id] = "basis";
        if (rg) for (let k = 0; k < 3; k++) { let s = 0; for (let j = 0; j < st.coef.length; j++) s += st.coef[j] * rg.xb[k][j]; X[k] += s; }
      } else {
        const nd = this.nodes[id];
        st = nd.stats(fl); used[id] = "exact";
        if (rg) for (let k = 0; k < 3; k++) { let s = 0; for (let r = 0; r < nd.nRows; r++) if (nd.op.used[r]) s += st.M[r] * nd.invS[r] * rg.MR[k][r]; X[k] += s; }
      }
      b += st.b; c += st.c;
      per.push({ id, b: st.b, c: st.c });
    }
    let ring = 0, ringK = -1;
    if (ids.every((id) => this.rings[id])) {
      for (let k = 0; k < 3; k++) {
        const Cr = ids.reduce((s, id) => s + this.rings[id].Cr[k], 0);
        const v = c > 0 && Cr > 0 ? (X[k] * X[k]) / (c * Cr) : 0;
        if (v > ring) { ring = v; ringK = k; }
      }
    }
    return { b, c, used, per, X, ring, ringK };
  }

  evaluate(h) {
    const { b, c, used, per, ring, ringK } = this.stats(h);
    const up = upperLimit(b, c, this.lim);
    const pr = profile(b, c);
    let dom = 0;
    per.forEach((q, i) => { if (q.c > per[dom].c) dom = i; });
    return { ...h, b, c, m_up: up.m_up, m_lo: up.m_lo, excludedAll: up.excludedAll, mHat: pr.mHat, supLR: pr.supLR,
      logE: this.logQ - pr.supLR, used, dom, domShare: c > 0 ? per[dom].c / c : 0, ring, ringK, pn: per.map((q) => [q.b, q.c]) };
  }

  // 點一個方向的細節：上限曲線（各距離取最鬆的運動方向）、每組資料的貢獻與拿掉它的上限、盲區
  detail({ lam, beta, R, psis = DEFAULT_PSIS, radii }) {
    const curve = radii.map((rr) => {
      const ev = psis.map((psi) => this.evaluate({ lam, beta, psi, radius: rr }));
      const w = loosest(ev);
      return { R: rr, m_up: w.m_up, psi: w.psi, excludedAll: w.excludedAll, ring: w.ring, exact: Object.values(w.used).filter((x) => x === "exact").length };
    });
    const ev = psis.map((psi) => this.evaluate({ lam, beta, psi, radius: R }));
    const w = loosest(ev);
    const st = this.stats({ lam, beta, psi: w.psi, radius: R });
    const loo = this.ids.length < 2 ? [] : st.per.map((q) => {
      const rest = this.ids.filter((x) => x !== q.id);
      const lv = this.levelOf(rest);
      const up = upperLimit(st.b - q.b, st.c - q.c, lv.lim);
      return { id: q.id, b: q.b, c: q.c, share: st.c > 0 ? q.c / st.c : 0, m_up_without: up.m_up, excludedAll_without: up.excludedAll, logQ_without: lv.logQ };
    });
    const per = st.per.map((q) => ({ id: q.id, b: q.b, c: q.c, share: st.c > 0 ? q.c / st.c : 0 }));
    return { lam, beta, R, psi: w.psi, m_up: w.m_up, excludedAll: w.excludedAll, ring: st.ring, ringR: st.ringK >= 0 ? RING_RADII[st.ringK] : null,
      ringFreeFactor: 1 / Math.sqrt(Math.max(1 - st.ring, 1e-12)), per, loo, curve };
  }

  // 翻號空臂：每個節點的「擬合後殘差」每格隨機 ±1（定位同一格兩列一起翻），加回擬合的干擾部分，重算分子 logQ。
  // 和原模型（run_lib_real_b 的 flip）同一種做法；亂數產生器不同（只當可信度標示，不做逐位元對拍）。
  flipLogQ(seed) {
    const B = new Float64Array(72), C = new Float64Array(72);
    let F = 0;
    const { TAU } = this.consts;
    for (const id of this.ids) {
      const nd = this.nodes[id], cs = this.catalogStats(id);
      const fit = this.postfit(id);
      const stride = nd.kind === "astrometry" ? 2 : 1;
      const rnd = mulberry32(hashSeed(seed, id));
      const y = Float64Array.from(nd.y);
      for (let r = nd.nPseudo; r < nd.nRows; r += stride) {
        const s = rnd() < 0.5 ? -1.0 : 1.0;
        for (let j = 0; j < stride; j++) {
          const q = r + j;
          y[q] = nd.hasData[q] ? fit[q] + s * (nd.y[q] - fit[q]) : 0.0;
        }
      }
      const e = nd.op.apply(y);
      const w = new Float64Array(nd.nRows);
      for (let r = 0; r < nd.nRows; r++) {
        if (!nd.op.used[r]) continue;
        const sr = nd.op.s[r];
        w[r] = e[r] / sr;
        F += -Math.log(TAU) - 0.5 * e[r] * e[r] / (TAU * TAU * sr) + 0.5 * e[r] * e[r] / sr;
      }
      for (let g = 0; g < 72; g++) {
        let s = 0; const M = cs.M[g];
        for (let r = 0; r < nd.nRows; r++) if (nd.op.used[r]) s += M[r] * w[r];
        B[g] += s; C[g] += cs.c[g];
      }
    }
    const lq = logQ(B, C, F, this.consts);
    return { seed, logQ: lq, detected: lq >= this.consts.THR };
  }

  // 整段加權最小平方（含虛擬列；權重 1/σ²），回傳擬合值 Aβ̂（_fit_lag1 的 beta）
  postfit(id) {
    if (this.fits[id]) return this.fits[id];
    const nd = this.nodes[id], p = nd.p;
    const rows = [];
    for (let r = 0; r < nd.nRows; r++) if (r < nd.nPseudo || nd.hasData[r]) rows.push(r);
    const A = new Float64Array(rows.length * p), y = new Float64Array(rows.length), w = new Float64Array(rows.length);
    rows.forEach((r, i) => { A.set(nd.A.subarray(r * p, r * p + p), i * p); y[i] = nd.y[r]; w[i] = 1 / (nd.sigma[r] * nd.sigma[r]); });
    const res = wlsResidual(A, rows.length, p, y, w);
    const fit = new Float64Array(nd.nRows);
    rows.forEach((r, i) => { fit[r] = y[i] - res[i]; });
    return (this.fits[id] = fit);
  }

  // 天空圖的一塊：像素 [p0, p1) × 軌道方向 psis，距離 R
  mapChunk(R, nside, p0, p1, psis = DEFAULT_PSIS) {
    const rows = [];
    for (let p = p0; p < p1; p++) {
      const d = pix2ang(nside, p);
      const per = psis.map((psi) => this.evaluate({ lam: d.lam, beta: d.beta, psi, radius: R }));
      rows.push({ pix: p, lam: d.lam, beta: d.beta, per });
    }
    return rows;
  }
}

// 地圖的摘要與讀出（主執行緒也能用；只需要 mapChunk 的結果）
export function summarize(rows, R) {
  // 每個方向取最鬆的上限（所有軌道方向中最大；任一軌道方向沒有資訊 → ∞；所有軌道方向都整個被排除 → null）
  const loose = rows.map((r) => {
    let m = null;
    for (const e of r.per) { if (e.m_up === null) continue; m = m === null ? e.m_up : Math.max(m, e.m_up); }
    return m;
  });
  const finite = loose.filter((m) => m !== null && Number.isFinite(m)).sort((a, b) => a - b);
  const q = (f) => finite[Math.min(finite.length - 1, Math.floor(f * finite.length))];
  let iMin = -1, iMax = -1;
  loose.forEach((m, i) => {
    if (m === null || !Number.isFinite(m)) return;
    if (iMin < 0 || m < loose[iMin]) iMin = i;
    if (iMax < 0 || m > loose[iMax]) iMax = i;
  });
  const nExcluded = loose.filter((m) => m === null).length;
  const nExact = rows.reduce((s, r) => s + r.per.reduce((t, e) => t + Object.values(e.used).filter((u) => u === "exact").length, 0), 0);
  const nAll = rows.reduce((s, r) => s + r.per.reduce((t, e) => t + Object.keys(e.used).length, 0), 0);
  const pick = (i) => (i < 0 ? null : { lam: rows[i].lam, beta: rows[i].beta, m_up: loose[i] });
  return { R, n: rows.length, loose, nExcluded, min: finite[0], median: q(0.5), p90: q(0.9), max: finite[finite.length - 1],
    tightest: pick(iMin), loosest: pick(iMax),
    tidalMedian: q(0.5) / R ** 3, exactShare: nAll ? nExact / nAll : 0 };
}

// 讀出（2r2／2r3 的語意；geo_swarm_r2._readout 的單機版，第 2 段補齊）：
//   存活＝½(E_主 + E_一致) < 1/α（2r2 的定義；一致性 e 值見 consistencyLogE）。天空圖的灰色（所有質量都被排除）只用主證據 ≥ 2/α，
//   是存活集合的外界；讀出另外要求各組資料對同一個質量一致，所以可信區域比「沒被塗灰」的範圍小。
//   沒偵測 → status no_detection、可信半徑 180°、不給方向；有偵測但這個距離沒有存活的假說 → class_failure、180°。
//   有偵測：找峰再判存活（2r2 也是 GN 細化到盆地再判）。剖面似然比最高的 4 個格點（彼此 ≥ 15°）各跑一次 Nelder–Mead
//     （λ、β、連續的運動方向 ψ），峰存活才算；另外從最好的存活格點做「只走存活點」的模式搜尋。主方向＝這些存活點中剖面似然比最高者，
//     存活的峰也加進存活集合一起分群。
//     [第 2 段煙霧] 先試過「合併 e 值最小」當主方向：一致性那一項會飽和（各組都很一致的地方 E_一致 都很小），rand012:900 選到離真值 130° 的點。
//     [第 2 段煙霧] 先試過「只從存活格點細化」：訊號強時存活區比格距小，格點全部踩空，in012 的 20 件有 4 件假整類失效、8 件漏掉。
//   每個存活格點歸給最近的錨（主方向、黃道鏡像、對蹠；離主方向 ≤ COVER_DEG 的錨併進主方向），且要在那個錨的 NEAR_DEG 內。
//   半徑＝群內存活格點離中心的最大角距＋一個格距（格點之間的存活區最多延伸到下一個格點；只有一個格點存活時就是一個格距）。
//     2r2 用「取樣到的存活點＋收斂盆地的 GN 等高線」；單機版整張天空圖都有格點，用格距補格點之間的部分（V3 量涵蓋率）。
//   鏡像、對蹠：群裡有存活格點 → alive（中心＝群裡剖面似然比最高者；半徑＝max(主半徑, 群內最大角距＋格距, 中心到錨)）；
//     沒有 → 從精確的雙胞胎幾何再細化一次（格點之間可能藏著小的存活區）：細化後存活、且還在錨的 NEAR_DEG 內 → alive；否則 excluded。
//     2r2 的 unexplored 在這裡不會出現：整張天空圖都算過，雙胞胎附近也細化過。
//   other＝三群之外剖面似然比最高的存活格點（半徑＝它 NEAR_DEG 內其餘存活格點的最大角距＋格距）。
export const NEAR_DEG = 30, COVER_DEG = 5;
const PSI_MAX = 85, NM_MAX = 300, PATTERN_MAX = 300, N_STARTS = 4, START_SEP = 15;
const D2R_ = Math.PI / 180, R2D_ = 180 / Math.PI;

function vec(lam, beta) { const l = lam * D2R_, b = beta * D2R_; return [Math.cos(b) * Math.cos(l), Math.cos(b) * Math.sin(l), Math.sin(b)]; }
function lonlat(v) { return { lam: (((Math.atan2(v[1], v[0]) * R2D_) % 360) + 360) % 360, beta: Math.asin(Math.max(-1, Math.min(1, v[2]))) * R2D_ }; }
function sepV(a, b) { return Math.acos(Math.max(-1, Math.min(1, a[0] * b[0] + a[1] * b[1] + a[2] * b[2]))) * R2D_; }

// 一致性 e 值（geo_swarm.evidence_consistency）：分子＝每組資料各自一個質量（各自對 12 個質量區間平均），分母＝全部共用一個質量的 sup。
//   質量區間照距離縮放 (R/50)³（同樣的潮汐強度；50 AU 時就是原模型的區間）。sup 不夾上下界（比原模型夾界的 sup 大 → e 值較小，保守）。
export function consistencyLogE(e, R, consts) {
  const k = (R / 50) ** 3, edges = consts.MASS_EDGES.map((x) => x * k), J = edges.length - 1;
  let lq = 0;
  for (const [b, c] of e.pn) {
    const lb = logBinIntegrals([b], [c], edges);
    let mx = -Infinity; for (const v of lb) mx = Math.max(mx, v);
    let s = 0; for (const v of lb) s += Math.exp(v - mx);
    lq += mx + Math.log(s) - Math.log(J);
  }
  return lq - e.supLR;
}

// 合併 e 值 log ½(E_主 + E_一致)（geo_swarm.combined_logE）
export function combinedLogE(survey, e, R) {
  const a = survey.logQ - e.supLR, b = consistencyLogE(e, R, survey.consts), mx = Math.max(a, b);
  return mx + Math.log(0.5 * (Math.exp(a - mx) + Math.exp(b - mx)));
}

export function aliveRO(survey, e, R) { return !e.excludedAll && combinedLogE(survey, e, R) < survey.consts.THR; }

// 從 (λ, β) 往東 dx°、往北 dy° 走（大圓，指數映射）
export function offsetDir(lam, beta, dx, dy) {
  const a = Math.hypot(dx, dy);
  if (a === 0) return { lam, beta };
  const p = vec(lam, beta), l = lam * D2R_, b = beta * D2R_;
  const e = [-Math.sin(l), Math.cos(l), 0], n = [-Math.sin(b) * Math.cos(l), -Math.sin(b) * Math.sin(l), Math.cos(b)];
  const ux = dx / a, uy = dy / a, ar = a * D2R_;
  return lonlat([0, 1, 2].map((k) => Math.cos(ar) * p[k] + Math.sin(ar) * (ux * e[k] + uy * n[k])));
}

// 模式搜尋：(東, 北, ψ) 三軸各正負一步，剖面似然比變大、且（requireAlive 時）新點存活就走；一輪都沒走就步長減半
// （方向 4° → 0.25°、ψ 16° → 1°）。回傳最好的點與它的合併 e 值。
export function refineMax(survey, h0, R, requireAlive, maxEval = PATTERN_MAX) {
  let cur = survey.evaluate({ lam: h0.lam, beta: h0.beta, psi: h0.psi, radius: R }), n = 1;
  let ds = 4, ps = 16;
  while ((ds >= 0.25 || ps >= 1) && n < maxEval) {
    let moved = false;
    for (const [dx, dy, dp] of [[ds, 0, 0], [-ds, 0, 0], [0, ds, 0], [0, -ds, 0], [0, 0, ps], [0, 0, -ps]]) {
      if (n >= maxEval) break;
      const q = offsetDir(cur.lam, cur.beta, dx, dy);
      const e = survey.evaluate({ lam: q.lam, beta: q.beta, psi: Math.max(-PSI_MAX, Math.min(PSI_MAX, cur.psi + dp)), radius: R });
      n++;
      if (e.supLR > cur.supLR && (!requireAlive || aliveRO(survey, e, R))) { cur = e; moved = true; }
    }
    if (!moved) { ds /= 2; ps /= 2; }
  }
  return { best: cur, logE: combinedLogE(survey, cur, R), nEval: n };
}

// Nelder–Mead（最大化剖面似然比；座標＝起點切平面的 (東°, 北°, ψ°)）：沿位置與 ψ 強相關的斜脊也走得動。
// 收斂（單形大小 < 0.02°，ψ 以 1/4 計）後，從最好的點用小單形（1°、1°、4°）再跑一次，兩次合計 ≤ maxEval 次評估。
// [第 2 段煙霧] 先用的是逐軸的模式搜尋：in012 的峰是一條斜脊，逐軸走不動，停在離真值 8–14° 的地方（真值本身存活）。
export function nelderMead(survey, h0, R, maxEval = NM_MAX) {
  let n = 0;
  const run = (start, steps, budget) => {
    const f = (v) => {
      const q = offsetDir(start.lam, start.beta, v[0], v[1]);
      n++;
      return survey.evaluate({ lam: q.lam, beta: q.beta, psi: Math.max(-PSI_MAX, Math.min(PSI_MAX, start.psi + v[2])), radius: R });
    };
    const val = (p) => -p.e.supLR;
    const n0 = n;
    let pts = [[0, 0, 0], [steps[0], 0, 0], [0, steps[1], 0], [0, 0, steps[2]]].map((v) => ({ v, e: f(v) }));
    while (n - n0 < budget) {
      pts.sort((a, b) => val(a) - val(b));
      const b = pts[0].v;
      let size = 0;
      for (const q of pts.slice(1)) size = Math.max(size, Math.hypot(q.v[0] - b[0], q.v[1] - b[1], (q.v[2] - b[2]) / 4));
      if (size < 0.02) break;
      const cen = [0, 1, 2].map((k) => (pts[0].v[k] + pts[1].v[k] + pts[2].v[k]) / 3), w = pts[3];
      const at = (t) => cen.map((c, k) => c + t * (w.v[k] - c));
      const r = { v: at(-1) }; r.e = f(r.v);
      if (val(r) < val(pts[0])) { const e = { v: at(-2) }; e.e = f(e.v); pts[3] = val(e) < val(r) ? e : r; }
      else if (val(r) < val(pts[2])) pts[3] = r;
      else {
        const outside = val(r) < val(w), co = { v: at(outside ? -0.5 : 0.5) }; co.e = f(co.v);
        if (val(co) < (outside ? val(r) : val(w))) pts[3] = co;
        else for (let i = 1; i < 4; i++) { const v = pts[i].v.map((x, k) => b[k] + 0.5 * (x - b[k])); pts[i] = { v, e: f(v) }; }
      }
    }
    pts.sort((a, b) => val(a) - val(b));
    return pts[0].e;
  };
  const first = run({ lam: h0.lam, beta: h0.beta, psi: h0.psi }, [3, 3, 12], Math.floor(maxEval * 2 / 3));
  const second = run({ lam: first.lam, beta: first.beta, psi: first.psi }, [1, 1, 4], maxEval - n);
  return { best: second.supLR >= first.supLR ? second : first, nEval: n };
}

export function readout(survey, rows, R) {
  if (!survey.detected) {
    return { detected: false, status: "no_detection", logQ: survey.logQ, radiusDeg: 180, n_candidates: 0,
      text: "沒偵測：資料不支持任何方向有攝動體；不給方向（可信半徑 180°）。" };
  }
  const spacing = Math.sqrt(4 * Math.PI / rows.length) * R2D_;           // 格距（整個天空的格點數）
  const all = [];
  for (const r of rows) for (const e of r.per) all.push(e);
  const logE = all.map((e) => combinedLogE(survey, e, R));
  const ai = all.map((_, i) => i).filter((i) => !all[i].excludedAll && logE[i] < survey.consts.THR);
  // 多起點：剖面似然比最高的 N_STARTS 個格點（彼此 ≥ START_SEP°）各跑一次 Nelder–Mead 找峰（不限存活），峰存活才算；
  // 另外從存活格點中最好的一個做「只走存活點」的模式搜尋。主方向＝這些存活點中剖面似然比最高者。
  let nEval = 0, best = null;
  const order = all.map((_, i) => i).sort((a, b) => all[b].supLR - all[a].supLR);
  const starts = [];
  for (const i of order) {
    const e = all[i];
    if (starts.every((q) => angleDeg(q.lam, q.beta, e.lam, e.beta) >= START_SEP)) starts.push(e);
    if (starts.length >= N_STARTS) break;
  }
  const peaks = [];
  for (const st of starts) {
    const r = nelderMead(survey, st, R);
    nEval += r.nEval;
    if (aliveRO(survey, r.best, R)) peaks.push(r.best);
  }
  for (const q of peaks) if (!best || q.supLR > best.supLR) best = q;
  if (ai.length) {
    let g0 = ai[0];
    for (const i of ai) if (all[i].supLR > all[g0].supLR) g0 = i;
    const rf = refineMax(survey, all[g0], R, true, PATTERN_MAX);
    nEval += rf.nEval;
    peaks.push(rf.best);
    if (!best || rf.best.supLR > best.supLR) best = rf.best;
  }
  if (!best) return { detected: true, status: "class_failure", logQ: survey.logQ, radiusDeg: 180, n_candidates: 0, nEval,
    text: "偵測到，但這個距離沒有任何方向能同時解釋各組資料：攝動體不在這個距離（或資料的前提有錯）。" };
  const bestLogE = combinedLogE(survey, best, R);
  const alive = ai.map((i) => all[i]).concat(peaks), aLogE = ai.map((i) => logE[i]).concat(peaks.map((q) => combinedLogE(survey, q, R)));
  const ms = vec(best.lam, best.beta);
  const U = alive.map((e) => vec(e.lam, e.beta));
  const dP = U.map((u) => sepV(u, ms));
  const anchors = [{ name: "mirror", u: [ms[0], ms[1], -ms[2]] }, { name: "antipode", u: ms.map((x) => -x) }];
  for (const a of anchors) { a.sep = sepV(a.u, ms); a.split = a.sep > COVER_DEG; a.d = U.map((u) => sepV(u, a.u)); }
  const nearest = U.map((_, i) => {
    let k = 0, dm = dP[i];
    anchors.forEach((a, j) => { if (a.split && a.d[i] < dm) { dm = a.d[i]; k = j + 1; } });
    return k;
  });
  const used = alive.map((_, i) => nearest[i] === 0 && dP[i] <= NEAR_DEG);
  let rAlive = 0, nAlive = 0;
  used.forEach((u, i) => { if (u) { rAlive = Math.max(rAlive, dP[i]); nAlive++; } });
  const radius1 = rAlive + spacing;
  const primary = { ...best, logE_combined: bestLogE, radiusDeg: radius1, r_alive: rAlive, n_alive: nAlive, spacing };
  const tw = twins({ lam: best.lam, beta: best.beta, psi: best.psi, radius: R });
  const out = {};
  anchors.forEach((a, j) => {
    const ent = { status: "within_primary", listed: false, alive: false, sep_from_primary_deg: a.sep };
    if (a.split) {
      const idx = [];
      alive.forEach((_, i) => { if (!used[i] && nearest[i] === j + 1 && a.d[i] <= NEAR_DEG) idx.push(i); });
      if (idx.length) {
        let c = idx[0];
        for (const i of idx) if (alive[i].supLR > alive[c].supLR) c = i;
        let ext = 0;
        for (const i of idx) ext = Math.max(ext, sepV(U[i], U[c]));
        for (const i of idx) used[i] = true;
        Object.assign(ent, { ...alive[c], status: "alive", listed: true, alive: true, radiusDeg: Math.max(radius1, ext + spacing, sepV(a.u, U[c])),
          n_alive: idx.length, logE_combined: aLogE[c] });
      } else {
        const r2 = nelderMead(survey, tw[a.name], R);
        nEval += r2.nEval;
        const e = r2.best, d = sepV(vec(e.lam, e.beta), a.u);
        if (aliveRO(survey, e, R) && d <= NEAR_DEG) {
          Object.assign(ent, { ...e, status: "alive", listed: true, alive: true, radiusDeg: Math.max(radius1, d), n_alive: 0, logE_combined: combinedLogE(survey, e, R), refined: true });
        } else {
          Object.assign(ent, { lam: tw[a.name].lam, beta: tw[a.name].beta, psi: tw[a.name].psi, status: "excluded", listed: false, alive: false,
            logE_combined: combinedLogE(survey, e, R), refined: true });
        }
      }
    }
    out[a.name] = ent;
  });
  let other = null, nRest = 0;
  const rest = alive.map((_, i) => i).filter((i) => !used[i]);
  if (rest.length) {
    let c = rest[0];
    for (const i of rest) if (alive[i].supLR > alive[c].supLR) c = i;
    let r3 = 0, n3 = 0;
    for (const i of rest) { const d = sepV(U[i], U[c]); if (d <= NEAR_DEG) { r3 = Math.max(r3, d); used[i] = true; n3++; } }
    other = { ...alive[c], radiusDeg: r3 + spacing, n_alive: n3, logE_combined: aLogE[c] };
    nRest = used.filter((u) => !u).length;
  }
  const nCand = 1 + (out.mirror.listed ? 1 : 0) + (out.antipode.listed ? 1 : 0) + (other ? 1 : 0);
  return { detected: true, status: "ok", logQ: survey.logQ, primary, radiusDeg: radius1, mirror: out.mirror, antipode: out.antipode,
    other, n_candidates: nCand, n_rest: nRest, nEval, spacing,
    text: `偵測到：最可能方向 黃經 ${best.lam.toFixed(1)}°、黃緯 ${best.beta.toFixed(1)}°，可信半徑 ${radius1.toFixed(1)}°。` };
}

export { npix, pix2ang };
