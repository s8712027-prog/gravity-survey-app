// 下一步觀測建議：哪一種新觀測最能縮小「方向 × 質量」的可能範圍（期望資訊增益，線性高斯）。
// 做法照 天文推論優化 r1 的 observation_planning.rank_observations_grid（對數域、共同亂數、成對標準誤），搬到 App 的規模：
//   假說＝天空圖的方向 × 運動方向（K 個）× 質量格（NM 個，距離 R 時取 [M_LO, M_HI]×(R/50)³，同潮汐強度）；
//   先驗＝目前資料的似然比 exp(m b − ½ m² c)（均勻先驗）；
//   候選觀測＝一個新的節點（自己的 6 個軌道初值＋常數偏差），未來資料 y＝m* r_g* ＋ 雜訊；
//   在白化的新息座標裡 b_g = m*·ρ_g·ρ_g* ＋ ρ_g·ξ（ξ ~ N(0, I)）、c_g = |ρ_g|²；
//   EIG ＝ H(先驗) − E[H(後驗)]，每次抽樣的後驗熵用 log-sum-exp 算；不同候選用同一組 (g*, m*, ξ 的亂數種子)。
// 記憶體：K × n（n＝候選節點用到的新息數，幾十個），不建 (K × 抽樣數) 的大矩陣。
import { ObsNode, nodeDesign } from "./nodes.js";
import { NodeBasis } from "./basis.js";
import { fleetOf } from "./geometry.js";
import { AU_KM, AU_M } from "./kepler.js";
import { ARCSEC, arcsecToKm } from "./upload.js";

// 預設候選（σ 都是每格的；標「假設」的是沒有實際資料撐的設定，畫面上可以改）
export const CANDIDATES = [
  { key: "mars", kind: "ranging", body: "Mars", arc: [2027.0, 2031.0], step: 1 / 12, sigma: 0.44, unit: "m",
    label: { zh: "火星測距延長 2027–2031（每月）", en: "Mars ranging, 2027–2031 (monthly)" },
    note: { zh: "σ＝現有火星資料近三年每月 σ 的中位數", en: "σ = median monthly σ of the built-in Mars data, last 3 years" } },
  { key: "pluto", kind: "astrometry", body: "Pluto", arc: [2027.0, 2031.0], step: 0.25, sigma: 0.02, unit: "arcsec",
    label: { zh: "冥王星現代定位 2027–2031（每季）", en: "Pluto astrometry, 2027–2031 (quarterly)" },
    note: { zh: "σ 是假設（Gaia 之後的照相定位，每季平均）", en: "σ is an assumption (post-Gaia astrometry, quarterly mean)" } },
  { key: "jupiter", kind: "ranging", body: "Jupiter", arc: [2031.0, 2035.0], step: 1 / 12, sigma: 10.0, unit: "m",
    label: { zh: "木星測距 2031–2035（每月）", en: "Jupiter ranging, 2031–2035 (monthly)" },
    note: { zh: "σ 是假設（探測船在木星系統時的測距）", en: "σ is an assumption (ranging to a spacecraft in the Jupiter system)" } },
  { key: "saturn", kind: "ranging", body: "Saturn", arc: [2027.0, 2031.0], step: 1 / 12, sigma: 4.5, unit: "m",
    label: { zh: "土星測距 2027–2031（每月；假設情境）", en: "Saturn ranging, 2027–2031 (monthly; hypothetical)" },
    note: { zh: "目前沒有太空船在土星；σ 取 INPOP 卡西尼號近年的每月 σ", en: "No spacecraft is at Saturn now; σ from recent INPOP Cassini months" } },
];

// 候選 → 節點表（y＝0、每格都有資料）
export function candidateSpec(cand) {
  const n = Math.round((cand.arc[1] - cand.arc[0]) / cand.step) + 1;
  const spec = { id: `cand_${cand.key}`, kind: cand.kind, body: cand.body, arc0: cand.arc[0], step: cand.step, n_epochs: n, n_pseudo: 0,
    label: cand.label };
  const geo = nodeDesign(spec);
  const A = [], sigma = [], years = [];
  for (let i = 0; i < n; i++) {
    const yr = geo.epochs[i];
    if (cand.kind === "ranging") {
      A.push([...geo.A6.subarray(6 * i, 6 * i + 6), 1.0 / AU_M]);
      sigma.push(cand.sigma / AU_M); years.push(yr);
    } else {
      const d = arcsecToKm(cand.body, yr, 0, 0, "ecliptic").dist_km;
      for (let comp = 0; comp < 2; comp++) {
        const r = (2 * i + comp) * 6;
        A.push([...geo.A6.subarray(r, r + 6), comp === 0 ? 1.0 / AU_KM : 0.0, comp === 1 ? 1.0 / AU_KM : 0.0]);
        sigma.push(cand.sigma * ARCSEC * d / AU_KM); years.push(yr);
      }
    }
  }
  return Object.assign(spec, { years, A, sigma, y: new Array(years.length).fill(0.0), has_data: new Array(years.length).fill(true),
    rows_per_epoch: cand.kind === "ranging" ? 1 : 2 });
}

// K 個假說在候選節點上的白化新息響應 ρ（K × n）
export function responses(spec, consts, hyps) {
  const node = new ObsNode(spec, consts);
  const basis = new NodeBasis(node);
  const used = [];
  for (let r = 0; r < node.nRows; r++) if (node.op.used[r]) used.push(r);
  const n = used.length, K = hyps.length;
  const rho = new Float64Array(K * n);
  const sq = used.map((r) => Math.sqrt(node.invS[r]));
  let nBasis = 0;
  hyps.forEach((h, k) => {
    const fl = fleetOf(h);
    let M;
    if (basis.applicable(fl)) { M = basis.innovations(basis.coefficients(fl)); nBasis++; } else M = node.stats(fl).M;
    for (let j = 0; j < n; j++) rho[k * n + j] = M[used[j]] * sq[j];
  });
  return { rho, n, K, basisShare: K ? nBasis / K : 0 };
}

// 質量格（距離 R）
export function massGrid(consts, R, nm = 24) {
  const s = (R / 50.0) ** 3, lo = Math.log(consts.M_LO * s), hi = Math.log(consts.M_HI * s);
  return Float64Array.from({ length: nm }, (_, i) => Math.exp(lo + (hi - lo) * (i + 0.5) / nm));
}

// 目前資料的對數權重 L0[g, m]（已正規化）與熵
export function currentPosterior(b, c, masses) {
  const K = b.length, NM = masses.length, L = new Float64Array(K * NM);
  let mx = -Infinity;
  for (let g = 0; g < K; g++) for (let j = 0; j < NM; j++) {
    const m = masses[j], v = m * b[g] - 0.5 * m * m * c[g];
    L[g * NM + j] = v; if (v > mx) mx = v;
  }
  let s = 0; for (let i = 0; i < L.length; i++) s += Math.exp(L[i] - mx);
  const lz = mx + Math.log(s);
  let H = 0;
  for (let i = 0; i < L.length; i++) { L[i] -= lz; const p = Math.exp(L[i]); if (p > 0) H -= p * L[i]; }
  return { L, H };
}

// 從目前的後驗抽 (g*, m*)（固定種子）
export function drawTruths(L, NM, nDraws, seed) {
  const rnd = mulberry32(seed >>> 0);
  const cdf = new Float64Array(L.length);
  let s = 0; for (let i = 0; i < L.length; i++) { s += Math.exp(L[i]); cdf[i] = s; }
  const g = new Int32Array(nDraws), m = new Int32Array(nDraws);
  for (let d = 0; d < nDraws; d++) {
    const u = rnd() * s;
    let lo = 0, hi = cdf.length - 1;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (cdf[mid] < u) lo = mid + 1; else hi = mid; }
    g[d] = Math.floor(lo / NM); m[d] = lo % NM;
  }
  return { g, m };
}

// 一個候選的 EIG（nats）：每次抽樣的資訊增益（給成對標準誤）
export function eigOf({ rho, n, K }, L0, H0, masses, truths, seed) {
  const NM = masses.length, D = truths.g.length;
  const c = new Float64Array(K);
  for (let g = 0; g < K; g++) { let s = 0; for (let j = 0; j < n; j++) s += rho[g * n + j] ** 2; c[g] = s; }
  const per = new Float64Array(D), b = new Float64Array(K), xi = new Float64Array(n), lw = new Float64Array(K * NM);
  for (let d = 0; d < D; d++) {
    normals(seed + d, xi);
    const gs = truths.g[d], ms = masses[truths.m[d]];
    for (let g = 0; g < K; g++) {
      let cross = 0, nz = 0;
      for (let j = 0; j < n; j++) { const r = rho[g * n + j]; cross += r * rho[gs * n + j]; nz += r * xi[j]; }
      b[g] = ms * cross + nz;
    }
    let mx = -Infinity;
    for (let g = 0; g < K; g++) for (let j = 0; j < NM; j++) {
      const m = masses[j], v = L0[g * NM + j] + m * b[g] - 0.5 * m * m * c[g];
      lw[g * NM + j] = v; if (v > mx) mx = v;
    }
    let s = 0; for (let i = 0; i < lw.length; i++) s += Math.exp(lw[i] - mx);
    const lz = mx + Math.log(s);
    let H = 0;
    for (let i = 0; i < lw.length; i++) { const l = lw[i] - lz, p = Math.exp(l); if (p > 0) H -= p * l; }
    per[d] = H0 - H;
  }
  let mean = 0; for (const v of per) mean += v; mean /= D;
  let v2 = 0; for (const v of per) v2 += (v - mean) ** 2;
  return { eig: mean, se: Math.sqrt(v2 / (D - 1) / D), per };
}

// 兩個候選的成對差的標準誤（共同亂數）
export function pairedSE(a, b) {
  const D = a.length; let m = 0; for (let i = 0; i < D; i++) m += a[i] - b[i]; m /= D;
  let v = 0; for (let i = 0; i < D; i++) v += (a[i] - b[i] - m) ** 2;
  return { diff: m, se: Math.sqrt(v / (D - 1) / D) };
}

function mulberry32(a) {
  return () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
export function normals(seed, out) {
  const rnd = mulberry32((seed * 2654435761) >>> 0);
  for (let i = 0; i < out.length; i += 2) {
    let u = rnd(); while (u <= 0) u = rnd();
    const v = rnd(), r = Math.sqrt(-2 * Math.log(u));
    out[i] = r * Math.cos(2 * Math.PI * v);
    if (i + 1 < out.length) out[i + 1] = r * Math.sin(2 * Math.PI * v);
  }
}
