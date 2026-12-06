// 正向模型：狀態轉移矩陣 Φ（細格）＋常數變異法的受迫擾動。
// 照原模型 forward_fast._fine_stm_cached、forced_quad、tidal_acc_batch（常數變異法 δ(t)=Φ(t)∫Φ(s)⁻¹[0;a(s)]ds、複合 Simpson）。
// Φ 的積分：原模型用 scipy DOP853（rtol 1e-11）在細格上取值；這裡用固定步長 RK4，每個細格間隔再切 m 段，
// m 讓「步長×平均運動」≤ 0.001（地球 18 段、火星 10 段、土星與冥王星 1 段）；對 scipy 的相對差見 tests/v1_forward.test.mjs。
import { coarseFromTimes, fineGrid } from "./numeric.js";
import { orbitOf, gravityGradient } from "./kepler.js";
import { inv } from "./linalg.js";

export const SUB = 30;
const CACHE = new Map();

function rhs(orbit, t, y, out, st, G) {
  orbit.state(t, st);
  gravityGradient(st[0], st[1], st[2], G);
  // y = Φ（6×6，列優先）；dΦ/dt = [[0, I], [G, 0]] Φ
  for (let j = 0; j < 6; j++) {
    out[0 * 6 + j] = y[3 * 6 + j];
    out[1 * 6 + j] = y[4 * 6 + j];
    out[2 * 6 + j] = y[5 * 6 + j];
    for (let i = 0; i < 3; i++) {
      out[(3 + i) * 6 + j] = G[3 * i] * y[0 * 6 + j] + G[3 * i + 1] * y[1 * 6 + j] + G[3 * i + 2] * y[2 * 6 + j];
    }
  }
}

// 細格上的參考狀態、Φ、Φ⁻¹（每個天體＋時間格快取一次）
export function fineStm(body, times, sub = SUB) {
  const coarse = coarseFromTimes(times);
  const key = `${body}|${coarse[0]}|${coarse[coarse.length - 1]}|${coarse.length}|${sub}`;
  if (CACHE.has(key)) return CACHE.get(key);
  const orbit = orbitOf(body);
  const fine = fineGrid(coarse, sub);
  const K = fine.length;
  const Phi = new Float64Array(K * 36), PhiInv = new Float64Array(K * 36), ref = new Float64Array(K * 6);
  let y = new Float64Array(36);
  for (let i = 0; i < 6; i++) y[i * 6 + i] = 1;
  const k1 = new Float64Array(36), k2 = new Float64Array(36), k3 = new Float64Array(36), k4 = new Float64Array(36), tmp = new Float64Array(36);
  const st = new Float64Array(6), G = new Float64Array(9);
  const hFine = fine.length > 1 ? fine[1] - fine[0] : 0;
  const m = Math.max(1, Math.ceil(Math.abs(hFine) * orbit.meanMotion / 0.001));
  Phi.set(y, 0);
  for (let k = 0; k < K; k++) {
    if (k > 0) {
      const t0 = fine[k - 1], h = (fine[k] - t0) / m;
      for (let s = 0; s < m; s++) {
        const t = t0 + s * h;
        rhs(orbit, t, y, k1, st, G);
        for (let i = 0; i < 36; i++) tmp[i] = y[i] + 0.5 * h * k1[i];
        rhs(orbit, t + 0.5 * h, tmp, k2, st, G);
        for (let i = 0; i < 36; i++) tmp[i] = y[i] + 0.5 * h * k2[i];
        rhs(orbit, t + 0.5 * h, tmp, k3, st, G);
        for (let i = 0; i < 36; i++) tmp[i] = y[i] + h * k3[i];
        rhs(orbit, t + h, tmp, k4, st, G);
        for (let i = 0; i < 36; i++) y[i] += (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
      }
      Phi.set(y, k * 36);
    }
    PhiInv.set(inv(Phi.subarray(k * 36, k * 36 + 36), 6), k * 36);
    orbit.state(fine[k], st);
    ref.set(st, k * 6);
  }
  const res = { body, coarse, fine, K, sub, Phi, PhiInv, ref, nOut: coarse.length };
  CACHE.set(key, res);
  return res;
}

// 細格上每點的加速度 → 受迫位置擾動 δ [n×3]（Simpson 逐段累加，同 forced_quad）
export function forcedFromAcc(stm, acc) {
  const { K, sub, Phi, PhiInv, coarse, nOut } = stm;
  const g = new Float64Array(K * 6);
  for (let k = 0; k < K; k++) {
    const a0 = acc[3 * k], a1 = acc[3 * k + 1], a2 = acc[3 * k + 2];
    const b = k * 36;
    for (let i = 0; i < 6; i++) {
      g[6 * k + i] = PhiInv[b + i * 6 + 3] * a0 + PhiInv[b + i * 6 + 4] * a1 + PhiInv[b + i * 6 + 5] * a2;
    }
  }
  const w = new Float64Array(sub + 1).fill(1);
  for (let j = 1; j < sub; j++) w[j] = (j % 2 === 1) ? 4.0 : 2.0;
  const I = new Float64Array(nOut * 6);
  const seg = new Float64Array(6);
  for (let i = 0; i < nOut - 1; i++) {
    const h = (coarse[i + 1] - coarse[i]) / sub;
    seg.fill(0);
    for (let j = 0; j <= sub; j++) {
      const kk = i * sub + j;
      for (let c = 0; c < 6; c++) seg[c] += w[j] * g[6 * kk + c];
    }
    for (let c = 0; c < 6; c++) I[6 * (i + 1) + c] = I[6 * i + c] + (h / 3.0) * seg[c];
  }
  const delta = new Float64Array(nOut * 3);
  for (let i = 0; i < nOut; i++) {
    const b = i * sub * 36;
    for (let r = 0; r < 3; r++) {
      let s = 0;
      for (let c = 0; c < 6; c++) s += Phi[b + r * 6 + c] * I[6 * i + c];
      delta[3 * i + r] = s;
    }
  }
  return delta;
}

// 精確的潮汐加速度（直接項−間接項），同 tidal_acc_batch（N=1）
export function tidalAcc(stm, fleet, includeIndirect = true) {
  const { K, fine, ref } = stm;
  const acc = new Float64Array(K * 3);
  const R = new Float64Array(3);
  for (let k = 0; k < K; k++) {
    fleet.position(fine[k], R);
    const dx = R[0] - ref[6 * k], dy = R[1] - ref[6 * k + 1], dz = R[2] - ref[6 * k + 2];
    const dn3 = Math.sqrt(dx * dx + dy * dy + dz * dz) ** 3;
    let ax = dx / dn3, ay = dy / dn3, az = dz / dn3;
    if (includeIndirect) {
      const Rn3 = Math.sqrt(R[0] * R[0] + R[1] * R[1] + R[2] * R[2]) ** 3;
      ax -= R[0] / Rn3; ay -= R[1] / Rn3; az -= R[2] / Rn3;
    }
    acc[3 * k] = fleet.gm * ax; acc[3 * k + 1] = fleet.gm * ay; acc[3 * k + 2] = fleet.gm * az;
  }
  return acc;
}

export function forcedQuad(body, fleet, times) {
  const stm = fineStm(body, times);
  return forcedFromAcc(stm, tidalAcc(stm, fleet));
}

// 同 forcedFromAcc(stm, tidalAcc(stm, fleet))，但加速度不落地、Φ⁻¹ 只讀要用的 18 個元素、暫存陣列重複使用。
// 每一步的算式和順序都和上面兩個函式相同 → 結果逐位元相同（tests/v1_forward.test.mjs 另外核對）。
export function forcedTidal(stm, fleet) {
  const { K, sub, fine, ref, PhiInv, Phi, coarse, nOut } = stm;
  if (!stm.gBuf) {
    stm.gBuf = new Float64Array(K * 6);
    stm.inv18 = new Float64Array(K * 18);
    for (let k = 0; k < K; k++) for (let i = 0; i < 6; i++) for (let j = 0; j < 3; j++) stm.inv18[18 * k + 3 * i + j] = PhiInv[k * 36 + i * 6 + 3 + j];
    stm.wSimp = new Float64Array(sub + 1).fill(1);
    for (let j = 1; j < sub; j++) stm.wSimp[j] = (j % 2 === 1) ? 4.0 : 2.0;
    stm.Ibuf = new Float64Array(nOut * 6);
  }
  const g = stm.gBuf, inv18 = stm.inv18, w = stm.wSimp, I = stm.Ibuf;
  const gm = fleet.gm, rad = fleet.radius, cO = fleet.cO, sO = fleet.sO, ci = fleet.ci, si = fleet.si;
  const u0 = fleet.u0, nn = fleet.n, ep = fleet.epoch - 2000.0;
  for (let k = 0; k < K; k++) {
    const uu = u0 + nn * (fine[k] - ep);
    const cu = Math.cos(uu), su = Math.sin(uu);
    const R0 = rad * (cO * cu - sO * su * ci), R1 = rad * (sO * cu + cO * su * ci), R2 = rad * (su * si);
    const dx = R0 - ref[6 * k], dy = R1 - ref[6 * k + 1], dz = R2 - ref[6 * k + 2];
    const dn3 = Math.sqrt(dx * dx + dy * dy + dz * dz) ** 3;
    const Rn3 = Math.sqrt(R0 * R0 + R1 * R1 + R2 * R2) ** 3;
    const a0 = gm * (dx / dn3 - R0 / Rn3), a1 = gm * (dy / dn3 - R1 / Rn3), a2 = gm * (dz / dn3 - R2 / Rn3);
    const b = 18 * k;
    for (let i = 0; i < 6; i++) g[6 * k + i] = inv18[b + 3 * i] * a0 + inv18[b + 3 * i + 1] * a1 + inv18[b + 3 * i + 2] * a2;
  }
  I.fill(0, 0, 6);
  let s0, s1, s2, s3, s4, s5;
  for (let i = 0; i < nOut - 1; i++) {
    const h = (coarse[i + 1] - coarse[i]) / sub;
    s0 = s1 = s2 = s3 = s4 = s5 = 0;
    for (let j = 0; j <= sub; j++) {
      const o = 6 * (i * sub + j), wj = w[j];
      s0 += wj * g[o]; s1 += wj * g[o + 1]; s2 += wj * g[o + 2]; s3 += wj * g[o + 3]; s4 += wj * g[o + 4]; s5 += wj * g[o + 5];
    }
    const f = h / 3.0, p = 6 * i, q = 6 * (i + 1);
    I[q] = I[p] + f * s0; I[q + 1] = I[p + 1] + f * s1; I[q + 2] = I[p + 2] + f * s2;
    I[q + 3] = I[p + 3] + f * s3; I[q + 4] = I[p + 4] + f * s4; I[q + 5] = I[p + 5] + f * s5;
  }
  const delta = new Float64Array(nOut * 3);
  for (let i = 0; i < nOut; i++) {
    const b = i * sub * 36;
    for (let r = 0; r < 3; r++) {
      let s = 0;
      for (let c = 0; c < 6; c++) s += Phi[b + r * 6 + c] * I[6 * i + c];
      delta[3 * i + r] = s;
    }
  }
  return delta;
}

// 輸出時刻（粗格）的參考狀態與 Φ 的位置列 [n×3×6]
export function coarseStm(stm) {
  const { nOut, sub, Phi, ref } = stm;
  const pos = new Float64Array(nOut * 18), st = new Float64Array(nOut * 6);
  for (let i = 0; i < nOut; i++) {
    for (let r = 0; r < 3; r++) for (let c = 0; c < 6; c++) pos[18 * i + 6 * r + c] = Phi[i * sub * 36 + r * 6 + c];
    for (let c = 0; c < 6; c++) st[6 * i + c] = ref[i * sub * 6 + c];
  }
  return { pos, ref: st };
}
