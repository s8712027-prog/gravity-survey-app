// 證據與上限：照 geo_swarm.log_bin_integrals、geo_swarm_r1 的分子（目錄部分）、run_lib_real.upper_limits。
//   分子 Q ＝ W0·1（沒有攝動體）＋ WFREE·e^F（自由對手）＋ Σ_目錄幾何 Σ_質量區間 (W_CAT/(72·12))·區間平均似然比；
//   細格那 15% 的權重沒算到就從分子拿掉（只讓 e 值變小，保守）。分子事先固定（50 AU 的目錄），與要檢定的假說無關。
//   對任何假說 θ＝（方向、距離、軌道方向、質量 M）：e 值 E_θ = Q / LR_θ，LR_θ = exp(M b − ½ M² c)（b、c 是 θ 方向單位質量的統計量）。
//   E_θ ≥ 2/α 就排除 θ（照 R1：α＝0.01，再除 2 留給一致性檢定）。排除「質量 ≥ M」的最小 M ＝ (b + √(b² − 2c·lim))/c，lim ＝ log Q − log(2/α)。
import { logNdtr } from "./special.js";
import { logsumexp } from "./numeric.js";

export function logBinIntegrals(B, C, edges) {
  const G = B.length, J = edges.length - 1;
  const out = new Float64Array(G * J);
  for (let g = 0; g < G; g++) {
    const Bc = B[g], Cc = C[g];
    const tiny = Cc < 1e-30;
    if (tiny) continue;                                   // 沒有資料：區間平均 = 1（log 0）
    const mu = Bc / Cc, sq = Math.sqrt(Cc);
    for (let j = 0; j < J; j++) {
      const a = edges[j], b = edges[j + 1];
      const za = (a - mu) * sq, zb = (b - mu) * sq;
      const up = za > 0;
      const l1 = up ? logNdtr(-za) : logNdtr(zb);
      const l2 = up ? logNdtr(-zb) : logNdtr(za);
      const ldiff = l1 + Math.log1p(-Math.exp(Math.min(l2 - l1, -1e-300)));
      out[g * J + j] = Bc ** 2 / (2 * Cc) + 0.5 * Math.log(2 * Math.PI / Cc) + ldiff - Math.log(b - a);
    }
  }
  return out;
}

// 分子 log Q（目錄 72 幾何的 B、C；F＝自由對手的統計量）
export function logQ(Bcat, Ccat, F, consts) {
  const lr = logBinIntegrals(Bcat, Ccat, consts.MASS_EDGES);
  const terms = [Math.log(consts.W0), Math.log(consts.WFREE) + F];
  for (const v of lr) terms.push(consts.LP_CAT + v);
  return logsumexp(terms);
}

export function limitLevel(lq, consts) { return lq - consts.THR - Math.log(2.0); }

// 原模型的上限（夾在 [M_LO, M_HI]；c ≤ 0 → M_HI；全部質量都被排除 → null）
export function upperLimitClipped(b, c, lim, consts) {
  if (c <= 0) return consts.M_HI;
  const disc = b * b - 2.0 * c * lim;
  if (disc < 0) return null;
  return Math.min(Math.max((b + Math.sqrt(disc)) / c, consts.M_LO), consts.M_HI);
}

// App 用：不夾上界（距離可以遠到 800 AU，上限自然遠超過 0.5 地球質量）。
// 沒被排除的質量 ＝ {M > 0：M b − ½ M² c > lim}，是兩根 (b ∓ √disc)/c 之間與 M > 0 的交集：
//   lim < 0（沒偵測）：下根必為負 → [0, 上根)；
//   lim ≥ 0（有偵測）：可能是空的（disc < 0，或上根 ≤ 0：b 為負的方向，所有正質量都被排除）；非空時另有質量下限。
// 回傳 { m_up, m_lo, excludedAll }（全部排除時 m_up＝null）
export function upperLimit(b, c, lim) {
  if (!(c > 0)) return { m_up: Infinity, m_lo: 0, excludedAll: false };
  const disc = b * b - 2.0 * c * lim;
  if (disc < 0) return { m_up: null, m_lo: null, excludedAll: true };
  const r = Math.sqrt(disc);
  const hi = (b + r) / c, lo = (b - r) / c;
  if (hi <= 0) return { m_up: null, m_lo: null, excludedAll: true };
  return { m_up: hi, m_lo: Math.max(lo, 0), excludedAll: false };
}

// 最好的質量（剖面）與剖面對數似然比：M̂ = clip(b/c, lo, hi)、sup = M̂ b − ½ M̂² c
export function profile(b, c, lo = 0, hi = Infinity) {
  const mh = Math.min(Math.max(c > 0 ? b / c : 0, lo), hi);
  return { mHat: mh, supLR: mh * b - 0.5 * mh * mh * c };
}
