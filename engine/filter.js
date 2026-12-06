// 因果化擬合（新息）：geo_model.InnovationFilter 與 geo_cont.InnovationOperator 的同一個線性運算。
//   白化 Aw = A/σ，整段 QR 取 Q（只依設計、不看資料）；第 r 列在前綴正規矩陣 N_{r−1} 最小特徵值 > EIG_MIN 且 r ≥ p 時才產生新息：
//   K_r = N_{r−1}⁻¹ q_r，m_r = (ỹ_r − K_r·Σ_{s<r} q_s ỹ_s)·σ_r，s_r = (1 + q_r·K_r)·σ_r²。
// N 只會變大（每列加一個半正定項），最小特徵值不減 → 第一次通過之後每列都通過；這裡只檢查到第一次通過為止（結果相同）。
import { qrQ, solve, symMinEig } from "./linalg.js";

export const EIG_MIN = 1e-10;

export class InnovationOperator {
  constructor(A, sigma, n, p) {
    this.n = n; this.p = p;
    this.sigma = Float64Array.from(sigma);
    const Aw = new Float64Array(n * p);
    for (let r = 0; r < n; r++) for (let j = 0; j < p; j++) Aw[r * p + j] = A[r * p + j] / this.sigma[r];
    this.Q = qrQ(Aw, n, p);
    this.K = new Float64Array(n * p);
    this.s = new Float64Array(n).fill(NaN);
    this.used = new Uint8Array(n);
    const N = new Float64Array(p * p);
    let ready = false;
    for (let r = 0; r < n; r++) {
      const q = this.Q.subarray(r * p, r * p + p);
      if (r >= p && (ready || symMinEig(N, p) > EIG_MIN)) {
        ready = true;
        const g = solve(N, p, q, 1);
        let qg = 0;
        for (let j = 0; j < p; j++) { this.K[r * p + j] = g[j]; qg += q[j] * g[j]; }
        this.s[r] = (1 + qg) * this.sigma[r] * this.sigma[r];
        this.used[r] = 1;
      }
      for (let i = 0; i < p; i++) for (let j = 0; j < p; j++) N[i * p + j] += q[i] * q[j];
    }
  }

  // 一欄（原單位，長度 n）→ 新息平均（未用列為 0；用 used 判斷）
  apply(col, out = new Float64Array(this.n)) {
    const { n, p, Q, K, sigma, used } = this;
    const P = new Float64Array(p);
    for (let r = 0; r < n; r++) {
      const yw = col[r] / sigma[r];
      if (used[r]) {
        let kp = 0;
        for (let j = 0; j < p; j++) kp += K[r * p + j] * P[j];
        out[r] = (yw - kp) * sigma[r];
      } else out[r] = 0;
      for (let j = 0; j < p; j++) P[j] += Q[r * p + j] * yw;
    }
    return out;
  }
}
