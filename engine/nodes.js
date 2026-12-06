// 觀測節點：照原模型 geo_model.design_and_signals（earth_nuisance=False，基底設計）＋ geo_real／geo_real_b 的虛擬列。
//   測距：訊號 = u·(δ_目標 − δ_地球擬合後)，δ_地球擬合後＝地球受迫擾動扣掉「地球 6 個初始狀態」的最小平方擬合（地球軌道視為已知、6 參數）。
//   天文定位：每個時刻兩列（黃經、黃緯方向的橫向位移）。虛擬列（弱先驗）沒有攝動訊號，放在最前面。
// 節點持有自己的設計 A、σ、殘差 y（內建表或使用者上傳），新息運算子只依設計；資料那一側（新息 e、權重 e/s、自由對手的 f）建好就固定。
// 格內時間修正（段 2 補 2，只有上傳節點；spec.dt_years＝每列資料的平均時間減格心，年）：上傳表每格的值是格內各點的平均，
//   時間是那些點的平均時間，不是格心。強訊號時一個月內的變化大過誤差欄，只在格心算的模型連真值都會被否證
//   （土星範例表、100 AU、0.4 地球質量：照每點時間注入時真值方向的合併 log E 529、沒有方向存活；照格心注入就存活）。
//   修正：每格的模型值換成「相鄰 5 個格心值的 4 次插值多項式，在格內各點時間的平均」（靠邊時往內移、不足 5 格用全部）。
//   多項式對時間是線性的，只要格內時間差的 1–4 次動差（spec.dt_moments，每列 [E dt, E dt², E dt³, E dt⁴]，年；
//   權重和那一格的平均相同）。100 AU、1 地球質量、每日格注入時扣真值範本的擬合優度：沒有修正 440、一階 2.88、二階 2.03、
//   四次 1.14（上界 1.81）；四次在 2 地球質量是 1.36，到 5 地球質量 2.51 才超過（tools/check_bin_time.mjs）。
//   各組偏差欄是常數、虛擬列沒有動差，都不改。內建節點沒有 dt_moments，和原模型逐位元相同。
//   擬合優度（gof.js）原本自己做一階修正，段 2 補 2 起改由節點做、gof.js 不再重複。upload.js 重估雜訊時的軌道欄也用這個函式。
// 物理強化 1a（04_物理強化.md）：consts.EARTH_NUISANCE 為真時，測距節點的設計多地球初始狀態的欄（每格 −u·Φ_地球，
//   虛擬列為 0，有格內時間修正時照同樣修正），訊號改成 u·(δ_目標 − δ_地球)（原模型 earth_nuisance=True 的分支）。
//   地球 6 欄裡有 3 個方向是整個太陽系的剛體旋轉：距離不變、和目標天體的旋轉欄完全重合（設計少 3 維，
//   tools/check_earth_degeneracy.py：最小三個奇異值 ≈ 1e-16）。照原樣放 6 欄，濾波器會把 3 個數值雜訊方向當成干擾參數，
//   各實作吃掉的訊號都不同。所以只放和旋轉方向正交的 3 欄（Φ_地球 ξ_j ≈ e_j × r_地球 解出旋轉方向 ξ，取它的正交補）；
//   旋轉欄本來就在目標 6 欄的空間裡，欄空間和 6 欄版相同（精確算術下），模型不變。
//   每個節點各自一份地球參數（比共用一份保守）。天文定位不變。開關沒開時，程式走的路和原本逐位元相同。
// binWeights：第 e 格、格寬 step、動差 mom → 模板點（格的位移）與權重；值＝Σ 權重 × f(e＋位移)。
// maxDeg 只給比較工具用（tools/check_bin_time.mjs 重算 2 次插值的版本）；節點一律用 4。
export function binWeights(e, nEp, step, mom, maxDeg = 4) {
  const d = Math.min(maxDeg, nEp - 1);
  let s0 = Math.min(Math.max(e - (d >> 1), 0), nEp - 1 - d);
  const x = Array.from({ length: d + 1 }, (_, j) => s0 + j - e);          // 相對位移（格數）
  const mu = [1];                                                          // 以格寬為單位的動差
  for (let k = 1; k <= d; k++) mu.push(mom[k - 1] / step ** k);
  return x.map((xj, j) => {
    let c = [1];                                                           // L_j(τ) 的係數（由低到高次）
    for (let m = 0; m <= d; m++) {
      if (m === j) continue;
      const den = xj - x[m], nc = new Array(c.length + 1).fill(0);
      for (let q = 0; q < c.length; q++) { nc[q + 1] += c[q] / den; nc[q] -= c[q] * x[m] / den; }
      c = nc;
    }
    let w = 0; for (let q = 0; q < c.length; q++) w += c[q] * mu[q];
    return [xj, w];
  });
}
// 第 r 列（npz 個虛擬列、每格 rpe 列）的修正量：Σ 權重 × get(同分量的那一列) − get(r)
export function binShift(get, r, mom, npz, rpe, nEp, step) {
  const e = Math.floor((r - npz) / rpe);
  let v = 0;
  for (const [xj, w] of binWeights(e, nEp, step, mom)) v += w * get(r + xj * rpe);
  return v - get(r);
}
import { arangeNumpy } from "./numeric.js";
import { orbitOf } from "./kepler.js";
import { fineStm, forcedFromAcc, forcedTidal, coarseStm } from "./forward.js";
import { residualProjector, solve } from "./linalg.js";
import { InnovationOperator } from "./filter.js";

export class ObsNode {
  constructor(spec, consts) {
    this.id = spec.id; this.kind = spec.kind; this.body = spec.body; this.label = spec.label;
    this.nPseudo = spec.n_pseudo;
    this.consts = consts;
    this.years = Float64Array.from(spec.years);
    this.nRows = this.years.length;
    this.p = spec.A[0].length;
    this.A = Float64Array.from(spec.A.flat());
    this.sigma = Float64Array.from(spec.sigma);
    this.y = Float64Array.from(spec.y);
    this.hasData = Uint8Array.from(spec.has_data.map(Boolean));
    this.epochs = arangeNumpy(spec.arc0, spec.step, spec.n_epochs);
    this.t = this.epochs.map((yr) => yr - 2000.0);
    this.nEp = this.t.length;
    this.mom = spec.dt_moments && spec.dt_moments.some((m) => m && m.some((v) => v !== 0)) ? spec.dt_moments : null;
    this.rpe = (this.nRows - this.nPseudo) / this.nEp;
    this.step = spec.step;
    if (this.mom) {
      const A0 = Float64Array.from(this.A);
      for (let r = this.nPseudo; r < this.nRows; r++) if (this._moved(r))
        for (let c = 0; c < Math.min(6, this.p); c++) this.A[r * this.p + c] += this._shift((k) => A0[k * this.p + c], r);
    }
    this._geometry();
    this.earthCols = !!(consts && consts.EARTH_NUISANCE) && this.kind === "ranging";
    if (this.earthCols) this._addEarthColumns();
    this._dataSide();
  }

  // 1a：設計後面接地球的 3 個有效參數欄（只有測距；每格一列）
  _addEarthColumns() {
    if (this.rpe !== 1) throw new Error("測距節點每格應該只有一列");
    const n = this.nEp, K = earthNonRotation(this.Ae, this.refE, n), p0 = this.p, p = p0 + 3, A = new Float64Array(this.nRows * p);
    this.earthK = K;
    for (let r = 0; r < this.nRows; r++) A.set(this.A.subarray(r * p0, r * p0 + p0), r * p);
    for (let i = 0; i < n; i++) for (let c = 0; c < 6; c++) {
      let s = 0;
      for (let k = 0; k < 3; k++) s -= this.u[3 * i + k] * this.Ae[18 * i + 6 * k + c];
      for (let j = 0; j < 3; j++) A[(this.nPseudo + i) * p + p0 + j] += s * K[3 * c + j];
    }
    if (this.mom) {
      const A0 = Float64Array.from(A);
      for (let r = this.nPseudo; r < this.nRows; r++) if (this._moved(r))
        for (let c = p0; c < p; c++) A[r * p + c] += this._shift((k) => A0[k * p + c], r);
    }
    this.A = A; this.p = p;
  }

  _moved(r) { const m = this.mom[r]; return !!m && m.some((v) => v !== 0); }
  _shift(get, r) { return binShift(get, r, this.mom[r], this.nPseudo, this.rpe, this.nEp, this.step); }

  _geometry() {
    const n = this.nEp;
    this.stmT = fineStm(this.body, this.t);
    const cT = coarseStm(this.stmT);
    if (this.kind === "ranging") {
      this.stmE = fineStm("Earth", this.t);
      const cE = coarseStm(this.stmE);
      this.u = new Float64Array(n * 3);
      for (let i = 0; i < n; i++) {
        const d = [0, 1, 2].map((k) => cT.ref[6 * i + k] - cE.ref[6 * i + k]);
        const nn = Math.hypot(d[0], d[1], d[2]);
        for (let k = 0; k < 3; k++) this.u[3 * i + k] = d[k] / nn;
      }
      this.Ae = cE.pos;                                  // [3n × 6]：地球 Φ 的位置列
      this.refE = cE.ref;                                // 地球參考狀態（每格 6 個；1a 找旋轉方向用）
      this.projE = residualProjector(this.Ae, 3 * n, 6);
      this.A6 = new Float64Array(n * 6);                 // 設計（給核對）：u·Φ_目標
      for (let i = 0; i < n; i++) for (let c = 0; c < 6; c++) {
        let s = 0;
        for (let k = 0; k < 3; k++) s += this.u[3 * i + k] * cT.pos[18 * i + 6 * k + c];
        this.A6[i * 6 + c] = s;
      }
      this.rmax = Math.max(maxRadius(this.stmT), maxRadius(this.stmE));
    } else {
      const earth = orbitOf("Earth");
      const st = new Float64Array(6);
      this.E = new Float64Array(n * 6);                  // 每個時刻 [e_λ(3), e_β(3)]
      for (let k = 0; k < n; k++) {
        earth.state(this.epochs[k] - 2000.0, st);
        const s = [0, 1, 2].map((j) => cT.ref[6 * k + j] - st[j]);
        const sn = Math.hypot(s[0], s[1], s[2]);
        const sh = s.map((x) => x / sn);
        let el = [-sh[1], sh[0], 0.0];                    // cross([0,0,1], ŝ)
        const en = Math.hypot(el[0], el[1], el[2]);
        el = el.map((x) => x / en);
        const eb = [sh[1] * el[2] - sh[2] * el[1], sh[2] * el[0] - sh[0] * el[2], sh[0] * el[1] - sh[1] * el[0]];
        this.E.set([...el, ...eb], 6 * k);
      }
      this.A6 = new Float64Array(2 * n * 6);
      for (let k = 0; k < n; k++) for (let comp = 0; comp < 2; comp++) for (let c = 0; c < 6; c++) {
        let s = 0;
        for (let j = 0; j < 3; j++) s += this.E[6 * k + 3 * comp + j] * cT.pos[18 * k + 6 * j + c];
        this.A6[(2 * k + comp) * 6 + c] = s;
      }
      this.rmax = maxRadius(this.stmT);
    }
  }

  _dataSide() {
    const { TAU } = this.consts;
    this.op = new InnovationOperator(this.A, this.sigma, this.nRows, this.p);
    this.e = this.op.apply(this.y);
    this.w = new Float64Array(this.nRows);
    this.invS = new Float64Array(this.nRows);
    let f = 0, nUsed = 0;
    for (let r = 0; r < this.nRows; r++) {
      if (!this.op.used[r]) continue;
      const e = this.e[r], s = this.op.s[r];
      this.w[r] = e / s; this.invS[r] = 1 / s;
      f += -Math.log(TAU) - 0.5 * e * e / (TAU * TAU * s) + 0.5 * e * e / s;
      nUsed++;
    }
    this.f = f; this.nUsed = nUsed;
  }

  // 由細格加速度（目標天體、地球各一份）組成整欄訊號（含最前面的虛擬列）：基底用
  signalFromAcc(accT, accE) {
    return this.signalFromDelta(forcedFromAcc(this.stmT, accT), accE ? forcedFromAcc(this.stmE, accE) : null);
  }

  // 由受迫擾動 δ（目標天體、地球）組成整欄訊號
  signalFromDelta(dT, dE0) {
    const n = this.nEp, out = new Float64Array(this.nRows);
    if (this.kind === "ranging") {
      const dE = this.earthCols ? dE0 : this.projE(dE0);
      for (let i = 0; i < n; i++) {
        let s = 0;
        for (let k = 0; k < 3; k++) s += this.u[3 * i + k] * (dT[3 * i + k] - dE[3 * i + k]);
        out[this.nPseudo + i] = s;
      }
    } else {
      for (let k = 0; k < n; k++) for (let comp = 0; comp < 2; comp++) {
        let s = 0;
        for (let j = 0; j < 3; j++) s += this.E[6 * k + 3 * comp + j] * dT[3 * k + j];
        out[this.nPseudo + 2 * k + comp] = s;
      }
    }
    if (this.mom) {
      const S0 = Float64Array.from(out);
      for (let r = this.nPseudo; r < this.nRows; r++) if (this._moved(r)) out[r] += this._shift((k) => S0[k], r);
    }
    return out;
  }

  // 單位質量（1 地球質量）的預測訊號（精確算子）
  signal(fleet) {
    return this.signalFromDelta(forcedTidal(this.stmT, fleet), this.kind === "ranging" ? forcedTidal(this.stmE, fleet) : null);
  }

  // 一欄訊號 → 充分統計量 (b, c)：b = Σ m_r e_r/s_r、c = Σ m_r²/s_r（m＝新息平均）
  statsOfSignal(S) {
    const M = this.op.apply(S);
    let b = 0, c = 0;
    for (let r = 0; r < this.nRows; r++) {
      if (!this.op.used[r]) continue;
      b += M[r] * this.w[r];
      c += M[r] * M[r] * this.invS[r];
    }
    return { b, c, M };
  }

  stats(fleet) { return this.statsOfSignal(this.signal(fleet)); }
}

// 地球 6 個初始狀態裡和剛體旋轉正交的 3 維（6×3，列優先）。旋轉方向 ξ_j：Φ_位置 ξ_j ≈ e_j × r_地球（正規方程）；
// 正交補用 Gram–Schmidt 從單位向量裡挑。補空間怎麼挑都不影響欄空間（旋轉欄在目標天體欄裡），只要不和 ξ 退化。
export function earthNonRotation(P, ref, n) {
  const N = new Float64Array(36), B = new Float64Array(18);
  for (let i = 0; i < n; i++) {
    const r = [ref[6 * i], ref[6 * i + 1], ref[6 * i + 2]];
    const g = [[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]];      // e_x × r、e_y × r、e_z × r
    for (let k = 0; k < 3; k++) {
      const row = P.subarray(18 * i + 6 * k, 18 * i + 6 * k + 6);
      for (let a = 0; a < 6; a++) {
        for (let b = 0; b < 6; b++) N[6 * a + b] += row[a] * row[b];
        for (let j = 0; j < 3; j++) B[3 * a + j] += row[a] * g[j][k];
      }
    }
  }
  const X = solve(N, 6, B, 3);
  const basis = [];
  const orth = (v) => { for (const q of basis) { const d = q.reduce((s, x, i) => s + x * v[i], 0); for (let i = 0; i < 6; i++) v[i] -= d * q[i]; } return v; };
  const push = (v) => { const nv = Math.hypot(...v); basis.push(v.map((x) => x / nv)); };
  for (let j = 0; j < 3; j++) push(orth(Array.from({ length: 6 }, (_, a) => X[3 * a + j])));
  const K = new Float64Array(18);
  for (let j = 0; j < 3; j++) {
    let best = null, bn = -1;
    for (let e = 0; e < 6; e++) { const v = orth(Array.from({ length: 6 }, (_, a) => (a === e ? 1 : 0))); const nv = Math.hypot(...v); if (nv > bn) { bn = nv; best = v; } }
    push(best);
    for (let a = 0; a < 6; a++) K[3 * a + j] = basis[basis.length - 1][a];
  }
  return K;
}

function maxRadius(stm) {
  let m = 0;
  for (let k = 0; k < stm.K; k++) m = Math.max(m, Math.hypot(stm.ref[6 * k], stm.ref[6 * k + 1], stm.ref[6 * k + 2]));
  return m;
}

export function buildNodes(payload) {
  const out = {};
  for (const [id, spec] of Object.entries(payload.nodes)) out[id] = new ObsNode(spec, payload.consts);
  return out;
}

// 只算時間格的幾何與軌道設計欄 A6（上傳精靈用；和 ObsNode 走同一段 _geometry）
export function nodeDesign(spec) {
  const g = Object.create(ObsNode.prototype);
  g.kind = spec.kind; g.body = spec.body;
  g.epochs = arangeNumpy(spec.arc0, spec.step, spec.n_epochs);
  g.t = g.epochs.map((yr) => yr - 2000.0);
  g.nEp = g.t.length;
  g._geometry();
  return g;
}
