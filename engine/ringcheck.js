// 物理強化 1d（04_物理強化.md）：共用環的一致性。環模式（1b）讓全部資料共用一份古柏帶環的質量；這裡量各組資料要的環質量是不是一致。
//   每組資料各自一個環質量：環的訊號在訊號空間只留那一組的列（合併節點用 rowOf 拆；一般節點就是整個節點），過同一個新息運算子 → MR_g。
//   各組的欄加起來就是共用環的欄。k 欄加權最小平方：G_gh ＝ Σ MR_g·MR_h/s（同一個節點內）、b_g ＝ Σ MR_g·w、各組環質量 m̂ ＝ G⁻¹b。
//   一致性 e 值：虛無＝各組共用一個 μ（任意值）；對立＝μ_g ＝ μ ＋ δ_g，δ_g 獨立 N(0, τ²)。b 白化（用 b 的共變異數 Σ_b；白雜訊時 Σ_b ＝ G）、
//     投影掉 μ 的方向，剩 k−1 維的 s：虛無 N(0, I)、對立 N(0, I ＋ τ²K) → E(τ) ＝ det(I ＋ τ²K)^(−½)·exp(½ s′[I − (I ＋ τ²K)⁻¹]s)；τ 取 TAU_RING 平均。
//   每組各自一份環時的分子：k 欄一起扣（k＝1 就是 ring.js 的 catalogProfile）。
//   survey.js、ring.js 一個位元都不動。
import { RING_RADII } from "./survey.js";
import { RING_R } from "./ring.js";
import { Fleet } from "./kepler.js";
import { logQ } from "./evidence.js";
import { logsumexp } from "./numeric.js";

export const TAU_RING = [0.003, 0.01, 0.03, 0.1, 0.3];   // 地球質量
const RING_BODIES = 72;
const KR = RING_RADII.indexOf(RING_R);

// 一個（沒有新息運算子的）節點或合併節點的一組：72 顆環點（單位總質量）的訊號，加總順序同 survey.js 的 ringStats
function ringSignal(obs) {
  const S = new Float64Array(obs.nRows);
  for (let k = 0; k < RING_BODIES; k++) {
    const sg = obs.signal(new Fleet({ mass: 1.0 / RING_BODIES, radius: RING_R, inc: 0.0, node: 0.0, u: 360.0 * k / RING_BODIES, epoch: 2026.0 }));
    for (let r = 0; r < S.length; r++) S[r] += sg[r];
  }
  return S;
}

// 每組資料的環欄（新息空間）。回傳 [{ set, node, MR }]；合併節點拆成各組，其他節點一組
export function ringGroups(sv, ids) {
  const out = [];
  for (const id of ids) {
    const nd = sv.nodes[id];
    if (nd.joint) {
      nd.parts.forEach((q, i) => {
        const S = ringSignal(q), full = new Float64Array(nd.nRows), m = nd.rowOf[i];
        for (let r = 0; r < S.length; r++) full[m[r]] = S[r];
        out.push({ set: q.id, node: id, MR: nd.op.apply(full) });
      });
    } else out.push({ set: id, node: id, MR: sv.ringStats(id).MR[KR] });
  }
  return out;
}

// 參數：pieces＝[{ node, MR }]，params[g]＝第 g 個環質量用到的 pieces（共用一份＝每個節點一塊、同一個參數）
function gramOf(sv, params) {
  const k = params.length, G = new Float64Array(k * k), b = new Float64Array(k);
  for (let g = 0; g < k; g++) {
    for (const P of params[g]) {
      const nd = sv.nodes[P.node], used = nd.op.used;
      for (let r = 0; r < nd.nRows; r++) if (used[r]) b[g] += P.MR[r] * nd.w[r];
    }
    for (let h = 0; h < k; h++) {
      let s = 0;
      for (const P of params[g]) for (const Q of params[h]) {
        if (P.node !== Q.node) continue;
        const nd = sv.nodes[P.node], used = nd.op.used, invS = nd.invS;
        for (let r = 0; r < nd.nRows; r++) if (used[r]) s += P.MR[r] * invS[r] * Q.MR[r];
      }
      G[g * k + h] = s;
    }
  }
  return { G, b };
}

// 小矩陣（k ≤ 幾個）：Cholesky、三角解、對稱正定解
function chol(A, k) {
  const L = new Float64Array(k * k);
  for (let i = 0; i < k; i++) for (let j = 0; j <= i; j++) {
    let s = A[i * k + j];
    for (let m = 0; m < j; m++) s -= L[i * k + m] * L[j * k + m];
    if (i === j) { if (!(s > 0)) throw new Error("矩陣不是正定的"); L[i * k + i] = Math.sqrt(s); } else L[i * k + j] = s / L[j * k + j];
  }
  return L;
}
function lsolve(L, k, v) { const x = new Float64Array(k); for (let i = 0; i < k; i++) { let s = v[i]; for (let m = 0; m < i; m++) s -= L[i * k + m] * x[m]; x[i] = s / L[i * k + i]; } return x; }
function ltsolve(L, k, v) { const x = new Float64Array(k); for (let i = k - 1; i >= 0; i--) { let s = v[i]; for (let m = i + 1; m < k; m++) s -= L[m * k + i] * x[m]; x[i] = s / L[i * k + i]; } return x; }
function spdSolve(A, k, v) { const L = chol(A, k); return ltsolve(L, k, lsolve(L, k, v)); }
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };

// 一致性 e 值（見檔頭）。b、G（k×k）、Sb＝b 的共變異數（白雜訊＝G）。回傳 logE、χ²＝s′s、各 τ 的 log E
export function consistencyE(b, G, Sb = G, taus = TAU_RING) {
  const k = b.length;
  if (k < 2) return { logE: 0, chi2: 0, df: 0, logEtau: taus.map(() => 0) };
  const L = chol(Sb, k);
  const u = lsolve(L, k, b);
  const G1 = new Float64Array(k);
  for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) G1[i] += G[i * k + j];
  const a = lsolve(L, k, G1);
  const D = [];                                           // D 的第 j 欄 ＝ L⁻¹ G e_j
  for (let j = 0; j < k; j++) { const col = new Float64Array(k); for (let i = 0; i < k; i++) col[i] = G[i * k + j]; D.push(lsolve(L, k, col)); }
  // a 的正交補（Gram–Schmidt：先 a，再單位向量，丟掉幾乎相依的）
  const basis = [], U = [];
  const add = (v, keep) => {
    const w = Float64Array.from(v);
    for (const q of basis) { const c = dot(q, w); for (let i = 0; i < k; i++) w[i] -= c * q[i]; }
    const n = Math.sqrt(dot(w, w));
    if (n < 1e-8 * Math.sqrt(dot(v, v))) return;
    for (let i = 0; i < k; i++) w[i] /= n;
    basis.push(w); if (keep) U.push(w);
  };
  add(a, false);
  for (let j = 0; j < k && U.length < k - 1; j++) { const e = new Float64Array(k); e[j] = 1; add(e, true); }
  const d = U.length;
  const s = Float64Array.from(U.map((q) => dot(q, u)));
  const UD = U.map((q) => D.map((col) => dot(q, col)));   // (U′D)_{ij}
  const K = new Float64Array(d * d);
  for (let i = 0; i < d; i++) for (let j = 0; j < d; j++) K[i * d + j] = dot(UD[i], UD[j]);
  const logEtau = taus.map((t) => {
    const M = new Float64Array(d * d);
    for (let i = 0; i < d * d; i++) M[i] = t * t * K[i];
    for (let i = 0; i < d; i++) M[i * d + i] += 1;
    const Lm = chol(M, d);
    let logdet = 0;
    for (let i = 0; i < d; i++) logdet += 2 * Math.log(Lm[i * d + i]);
    const x = ltsolve(Lm, d, lsolve(Lm, d, s));
    return -0.5 * logdet + 0.5 * (dot(s, s) - dot(s, x));
  });
  return { logE: logsumexp(logEtau) - Math.log(taus.length), chi2: dot(s, s), df: d, logEtau };
}

// 各組的環質量與一致性（白雜訊；Sb 給了就用它當 b 的共變異數）
export function ringConsistency(sv, ids, groups = ringGroups(sv, ids), Sb = null) {
  const params = groups.map((g) => [g]);
  const { G, b } = gramOf(sv, params);
  const k = groups.length, S = Sb || G;
  const m = spdSolve(G, k, b);
  // 共變異數 G⁻¹ S G⁻¹
  const Ginv = [];
  for (let j = 0; j < k; j++) { const e = new Float64Array(k); e[j] = 1; Ginv.push(spdSolve(G, k, e)); }
  const sets = groups.map((g, i) => {
    let v = 0;
    for (let p = 0; p < k; p++) for (let q = 0; q < k; q++) v += Ginv[i][p] * S[p * k + q] * Ginv[i][q];
    return { set: g.set, node: g.node, mass: m[i], sigma: Math.sqrt(v) };
  });
  return { sets, G, b, ...consistencyE(b, G, S) };
}

// 分子：params 的每個環質量都自由（k 欄一起扣）。params 省略＝每組各自一份
export function profileLogQ(sv, ids, params = ringGroups(sv, ids).map((g) => [g])) {
  const { TAU } = sv.consts;
  const k = params.length, { G, b } = gramOf(sv, params);
  const B = new Float64Array(72), C = new Float64Array(72);
  let F = 0;
  for (const id of ids) {
    const s = sv.catalogStats(id);
    for (let c = 0; c < 72; c++) { B[c] += s.b[c]; C[c] += s.c[c]; }
    F += sv.nodes[id].f;
  }
  const Gb = spdSolve(G, k, b);
  for (let c = 0; c < 72; c++) {
    const X = new Float64Array(k);
    for (let g = 0; g < k; g++) for (const P of params[g]) {
      const nd = sv.nodes[P.node], M = sv.catalogStats(P.node).M[c], used = nd.op.used, invS = nd.invS;
      for (let r = 0; r < nd.nRows; r++) if (used[r]) X[g] += M[r] * invS[r] * P.MR[r];
    }
    B[c] -= dot(X, Gb);
    C[c] -= dot(X, spdSolve(G, k, X));
  }
  F += k * Math.log(TAU) - 0.5 * (1 - 1 / (TAU * TAU)) * dot(b, Gb);
  return { logQ: logQ(B, C, F, sv.consts), B, C, F, k };
}
