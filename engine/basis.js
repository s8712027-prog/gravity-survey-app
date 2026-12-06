// 遠場多極基底（新的；理論出自 R2 第九節的潮汐張量）。
//   遠處攝動體（距離 R、位置 R(t)、單位質量 GM）的潮汐位能 Φ(r,t) = GM[1/|R−r| − R·r/R³] = GM Σ_{l≥2} r^l P_l(R̂·r̂) / R^{l+1}。
//   取 l = 2, 3, 4（四極、八極、16 極）：每個 l 的項是 r 的 l 次齊次多項式 → 寫成單項式 x^a y^b z^c 的線性組合（6＋10＋15＝31 個）。
//   係數隨時間變（R̂ 慢慢轉），在每個節點自己的弧段上用 Legendre 二次多項式近似 → 每個節點 31×3＝93 個基底。
//   潮汐加速度 a = ∇Φ ＝ Σ 係數 × ∇(單項式) × P_k(τ)：每個基底的響應先用精確的正向算子（forcedFromAcc＋節點設計＋新息運算子）算好，
//   再壓成小向量 u_b（93）與小矩陣 Γ（93×93）：假說的 b = coefᵀ u_b、c = coefᵀ Γ coef。
// 適用條件（V4 量過才定，見 tests/v4_basis.test.mjs）：節點天體（含地球）離太陽最遠距離 ÷ R ≤ RATIO_MAX，且弧段內攝動體轉過的角度 ≤ ARC_MAX_RAD。
import { GM_SUN, EARTH_MASS_SUN } from "./kepler.js";

export const L_MIN = 2, L_MAX = 4, DEG_T = 2;
export const RATIO_MAX = 0.1;
export const ARC_MAX_RAD = 0.35;          // 約 20°
const NSAMP = 9;

// 單項式（l = 2..4），順序固定
export const MONOS = [];
for (let l = L_MIN; l <= L_MAX; l++) for (let a = l; a >= 0; a--) for (let b = l - a; b >= 0; b--) MONOS.push([a, b, l - a - b]);
const NM = MONOS.length;                    // 31
export const NB = NM * (DEG_T + 1);         // 93
const MONO_INDEX = new Map(MONOS.map((m, i) => [m.join(","), i]));

function fact(n) { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; }
// (x X + y Y + z Z)^j 的展開：[(a,b,c), 係數]（X、Y、Z 的次方與 x、y、z 相同）
function powS(j) {
  const out = [];
  for (let a = j; a >= 0; a--) for (let b = j - a; b >= 0; b--) out.push([[a, b, j - a - b], fact(j) / (fact(a) * fact(b) * fact(j - a - b))]);
  return out;
}
function powRho2(i) {   // (x²+y²+z²)^i
  const out = [];
  for (let a = i; a >= 0; a--) for (let b = i - a; b >= 0; b--) out.push([[2 * a, 2 * b, 2 * (i - a - b)], fact(i) / (fact(a) * fact(b) * fact(i - a - b))]);
  return out;
}
// r^l P_l(μ) ＝ Σ_j w_j s^j ρ^{l−j}（s ＝ R̂·r、ρ² ＝ r·r）
const LEG = { 2: [[2, 1.5], [0, -0.5]], 3: [[3, 2.5], [1, -1.5]], 4: [[4, 35 / 8], [2, -30 / 8], [0, 3 / 8]] };
// 係數表：單項式索引、常數、X^a1 Y^b1 Z^c1（R̂ 分量的次方）、l
const TERMS = [];
for (let l = L_MIN; l <= L_MAX; l++) {
  for (const [j, wj] of LEG[l]) {
    for (const [e1, c1] of powS(j)) for (const [e2, c2] of powRho2((l - j) / 2)) {
      const key = [e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2]].join(",");
      TERMS.push({ m: MONO_INDEX.get(key), k: wj * c1 * c2, e: e1, l });
    }
  }
}

// 單項式的梯度在 (x,y,z)：寫進 out[NM*3]
function monoGrads(x, y, z, out) {
  const px = [1, x, x * x, x * x * x, x * x * x * x], py = [1, y, y * y, y * y * y, y * y * y * y], pz = [1, z, z * z, z * z * z, z * z * z * z];
  for (let i = 0; i < NM; i++) {
    const [a, b, c] = MONOS[i];
    out[3 * i] = a ? a * px[a - 1] * py[b] * pz[c] : 0;
    out[3 * i + 1] = b ? b * px[a] * py[b - 1] * pz[c] : 0;
    out[3 * i + 2] = c ? c * px[a] * py[b] * pz[c - 1] : 0;
  }
}

function legendre(k, x) { return k === 0 ? 1 : k === 1 ? x : 1.5 * x * x - 0.5; }

// 節點的基底：93 欄的響應壓成 u_b、Γ
export class NodeBasis {
  constructor(node) {
    this.node = node;
    const t = node.t;
    this.tm = 0.5 * (t[0] + t[t.length - 1]);
    this.th = 0.5 * (t[t.length - 1] - t[0]);
    this.span = t[t.length - 1] - t[0];
    // 每個基底欄的新息平均
    const accFor = (stm) => {
      const K = stm.K, G = new Float64Array(NM * 3);
      const per = Array.from({ length: NB }, () => new Float64Array(K * 3));
      for (let q = 0; q < K; q++) {
        monoGrads(stm.ref[6 * q], stm.ref[6 * q + 1], stm.ref[6 * q + 2], G);
        const tau = (stm.fine[q] - this.tm) / this.th;
        for (let k = 0; k <= DEG_T; k++) {
          const P = legendre(k, tau);
          for (let i = 0; i < NM; i++) {
            const col = per[i * (DEG_T + 1) + k];
            col[3 * q] = P * G[3 * i]; col[3 * q + 1] = P * G[3 * i + 1]; col[3 * q + 2] = P * G[3 * i + 2];
          }
        }
      }
      return per;
    };
    const accT = accFor(node.stmT);
    const accE = node.kind === "ranging" ? accFor(node.stmE) : null;
    const n = node.nRows;
    const Mb = new Float64Array(NB * n);
    for (let j = 0; j < NB; j++) {
      const S = node.signalFromAcc(accT[j], accE ? accE[j] : null);
      Mb.set(node.op.apply(S), j * n);
    }
    this.u = new Float64Array(NB);
    this.Gam = new Float64Array(NB * NB);
    for (let r = 0; r < n; r++) {
      if (!node.op.used[r]) continue;
      const w = node.w[r], is = node.invS[r];
      for (let i = 0; i < NB; i++) {
        const mi = Mb[i * n + r];
        if (mi === 0) continue;
        this.u[i] += mi * w;
        const mis = mi * is;
        for (let j = i; j < NB; j++) this.Gam[i * NB + j] += mis * Mb[j * n + r];
      }
    }
    for (let i = 0; i < NB; i++) for (let j = 0; j < i; j++) this.Gam[i * NB + j] = this.Gam[j * NB + i];
    this.Mb = Mb;                                   // 留給核對（V4）與之後的盲區圖
    // 係數擬合：Chebyshev 取樣點上的 Legendre 二次最小平方（3×NSAMP 的投影，與假說無關）
    this.tau = Array.from({ length: NSAMP }, (_, j) => Math.cos(Math.PI * (j + 0.5) / NSAMP));
    const V = this.tau.map((x) => [0, 1, 2].map((k) => legendre(k, x)));
    const VtV = [0, 1, 2].map((a) => [0, 1, 2].map((b) => V.reduce((s, row) => s + row[a] * row[b], 0)));
    const inv3 = invert3(VtV);
    this.proj = [0, 1, 2].map((k) => V.map((row) => inv3[k][0] * row[0] + inv3[k][1] * row[1] + inv3[k][2] * row[2]));
  }

  applicable(fleet) {
    return this.node.rmax / fleet.radius <= RATIO_MAX && fleet.n * this.span <= ARC_MAX_RAD;
  }

  // 假說（艦隊）在這個節點弧段上的 93 個係數
  coefficients(fleet) {
    const gm = GM_SUN * fleet.mass * EARTH_MASS_SUN;
    const samples = new Float64Array(NSAMP * NM);
    const R = new Float64Array(3);
    for (let j = 0; j < NSAMP; j++) {
      fleet.position(this.tm + this.th * this.tau[j], R);
      const Rn = Math.hypot(R[0], R[1], R[2]);
      const X = [1, R[0] / Rn, (R[0] / Rn) ** 2, (R[0] / Rn) ** 3, (R[0] / Rn) ** 4];
      const Y = [1, R[1] / Rn, (R[1] / Rn) ** 2, (R[1] / Rn) ** 3, (R[1] / Rn) ** 4];
      const Z = [1, R[2] / Rn, (R[2] / Rn) ** 2, (R[2] / Rn) ** 3, (R[2] / Rn) ** 4];
      const invR = [0, 0, gm / Rn ** 3, gm / Rn ** 4, gm / Rn ** 5];
      for (const T of TERMS) samples[j * NM + T.m] += T.k * X[T.e[0]] * Y[T.e[1]] * Z[T.e[2]] * invR[T.l];
    }
    const coef = new Float64Array(NB);
    for (let i = 0; i < NM; i++) for (let k = 0; k <= DEG_T; k++) {
      let s = 0;
      for (let j = 0; j < NSAMP; j++) s += this.proj[k][j] * samples[j * NM + i];
      coef[i * (DEG_T + 1) + k] = s;
    }
    return coef;
  }

  stats(fleet) {
    const a = this.coefficients(fleet);
    let b = 0, c = 0;
    for (let i = 0; i < NB; i++) {
      if (a[i] === 0) continue;
      b += a[i] * this.u[i];
      let gi = 0;
      for (let j = 0; j < NB; j++) gi += this.Gam[i * NB + j] * a[j];
      c += a[i] * gi;
    }
    return { b, c, coef: a };
  }

  // 基底重建的新息平均欄（核對用）
  innovations(coef) {
    const n = this.node.nRows, M = new Float64Array(n);
    for (let j = 0; j < NB; j++) { const a = coef[j]; if (a) for (let r = 0; r < n; r++) M[r] += a * this.Mb[j * n + r]; }
    return M;
  }
}

function invert3(m) {
  const [[a, b, c], [d, e, f], [g, h, i]] = m;
  const A = e * i - f * h, B = -(d * i - f * g), C = d * h - e * g;
  const det = a * A + b * B + c * C;
  return [[A / det, -(b * i - c * h) / det, (b * f - c * e) / det],
    [B / det, (a * i - c * g) / det, -(a * f - c * d) / det],
    [C / det, -(a * h - b * g) / det, (a * e - b * d) / det]];
}
