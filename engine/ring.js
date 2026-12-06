// 物理強化 1b（04_物理強化.md）：古柏帶環的質量當干擾參數，全部資料共用一份，在節點之上精確扣掉。
//   每個節點照原模型各自濾波（新息不變）；環（黃道面、44 AU、72 顆等質量點，單位質量）的訊號欄用同一個新息運算子
//   算出新息平均 MR（survey.js 的 ringStats 已經算好）。環質量 μ 是一個純量，對新息做加權最小平方就是精確的剖面：
//     假說：b′ ＝ b − X·b_R/C_R、c′ ＝ c − X²/C_R（X＝假說×環、b_R＝資料×環、C_R＝環×環，都是各節點的 Σ M·M′/s 加總）；
//     分子：B′、C′ 同樣扣；F′ ＝ F ＋ log τ − ½(1 − 1/τ²)·b_R²/C_R（多一個參數：少一個新息維度、殘差能量少 b_R²/C_R）。
//   等於把環欄放進「全部資料的一個濾波器、起點不吃資料」；投影後資料的分布和 μ 無關，主證據 e 值照樣有效。
//   讀出的一致性 e 值：「每組各自一個質量」在共用環之下不能拆成各組相乘，凍結的 consistencyLogE 也扣不到環那一項，
//   所以環模式下 pn 給空陣列 → E_一致 ＝ exp(−supLR) ≤ 1（分子＝基準密度，恆有效、不幫忙縮小可信區域，保守）。
//   「決定的資料組」的占比用各節點沒扣環的 c；拿掉一組的上限、翻號空臂照環剖面重算。盲區（ring）在環模式下給 0（環已扣掉）。
//   基底快算的放大（tools/check_ring_basis.mjs）：扣環是加權內積下的正交投影，‖δM′‖ ≤ ‖δM‖，所以 M′ 的相對誤差最多是
//     M 的相對誤差 × √(c_基底/c′)；環吃掉大半資訊的方向會放大。用 V4 量到的基底誤差包絡 ε̂(R) ＝ 0.9%·(R_min/R)³
//     （V4 實測指數 3.4–3.8，取 3 偏保守）估上界，ε̂·√(c_基底/c′) ≥ 1%（V4 的標準）就整個假說改用精確算子。
//   survey.js 一個位元都不動（V3 凍結雜湊 58e8eb25）；這裡是子類別。
import { Survey, RING_RADII } from "./survey.js";
import { fleetOf } from "./geometry.js";
import { logQ, limitLevel, upperLimit } from "./evidence.js";
import { RATIO_MAX, ARC_MAX_RAD } from "./basis.js";

export const RING_R = 44.0;
const KR = RING_RADII.indexOf(RING_R);
export const ENV_EPS = 0.009, ENV_POW = 3, ENV_TARGET = 0.01;

export class RingSurvey extends Survey {
  constructor(payload) {
    super(payload);
    this.ringMode = true;
    this.ringAuxs = {};
    this.rmins = {};
    this.ampGuard = true;     // 放大守衛；只有可行性檢查（tools/check_ring_basis.mjs）會關掉它，量沒有守衛時的誤差
  }

  addNode(spec) {
    const r = super.addNode(spec);
    delete this.ringAuxs[spec.id];
    delete this.rmins[spec.id];
    return r;
  }

  // 基底的適用起點（同 tests/v4_basis.test.mjs：比例條件與弧段角度條件取大的）
  rminOf(id) {
    if (this.rmins[id] !== undefined) return this.rmins[id];
    const B = this.basis(id);
    return (this.rmins[id] = Math.max(this.nodes[id].rmax / RATIO_MAX, Math.cbrt(4 * Math.PI ** 2 * B.span ** 2 / ARC_MAX_RAD ** 2)));
  }

  // 一個節點的環量：b_R（資料×環）、C_R（環×環）、72 個目錄方向的交叉項 Xc
  ringAux(id) {
    if (this.ringAuxs[id]) return this.ringAuxs[id];
    const nd = this.nodes[id], rg = this.ringStats(id), cs = this.catalogStats(id), MR = rg.MR[KR], n = nd.nRows, used = nd.op.used;
    let bR = 0;
    for (let r = 0; r < n; r++) if (used[r]) bR += MR[r] * nd.w[r];
    const Xc = new Float64Array(72);
    for (let g = 0; g < 72; g++) {
      const M = cs.M[g];
      let s = 0;
      for (let r = 0; r < n; r++) if (used[r]) s += M[r] * nd.invS[r] * MR[r];
      Xc[g] = s;
    }
    return (this.ringAuxs[id] = { bR, Cr: rg.Cr[KR], Xc });
  }

  ringTotals(ids) {
    let bR = 0, Cr = 0;
    for (const id of ids) { const a = this.ringAux(id); bR += a.bR; Cr += a.Cr; }
    return { bR, Cr };
  }

  // 72 個目錄方向扣環後的 B′、C′ 與 F′（分子用；tests/ring_nuisance.test.mjs 也直接拿來對參考）
  catalogProfile(ids) {
    const { TAU } = this.consts;
    const B = new Float64Array(72), C = new Float64Array(72), X = new Float64Array(72);
    let F = 0;
    for (const id of ids) {
      const s = this.catalogStats(id), a = this.ringAux(id);
      for (let g = 0; g < 72; g++) { B[g] += s.b[g]; C[g] += s.c[g]; X[g] += a.Xc[g]; }
      F += this.nodes[id].f;
    }
    const { bR, Cr } = this.ringTotals(ids);
    const C0 = Float64Array.from(C);
    for (let g = 0; g < 72; g++) { B[g] -= X[g] * bR / Cr; C[g] -= X[g] * X[g] / Cr; }
    F += Math.log(TAU) - 0.5 * (1 - 1 / (TAU * TAU)) * bR * bR / Cr;
    return { B, C, F, C0, X, bR, Cr };
  }

  levelOf(ids) {
    const { B, C, F, bR, Cr } = this.catalogProfile(ids);
    const lq = logQ(B, C, F, this.consts);
    return { logQ: lq, lim: limitLevel(lq, this.consts), detected: lq >= this.consts.THR, ringMass: bR / Cr, ringMassSigma: 1 / Math.sqrt(Cr) };
  }

  // 一個假說：各節點沒扣環的 b、c 與和環的交叉項（基底或精確，同 Survey.stats 的分派），再扣共用的環；
  //   基底誤差放大的上界 ≥ 1% 就整個假說改用精確（forced）
  stats(h, ids = this.ids) {
    const fl = fleetOf(h);
    const { bR, Cr } = this.ringTotals(ids);
    const run = (allowBasis) => {
      let b = 0, c = 0, X = 0, eps = 0, cb = 0;
      const used = {}, per = [];
      for (const id of ids) {
        const B = this.basis(id), rg = this.ringStats(id);
        let st, xr = 0;
        if (allowBasis && B.applicable(fl)) {
          st = B.stats(fl); used[id] = "basis";
          const xb = rg.xb[KR];
          for (let j = 0; j < st.coef.length; j++) xr += st.coef[j] * xb[j];
          eps = Math.max(eps, ENV_EPS * (this.rminOf(id) / fl.radius) ** ENV_POW); cb += st.c;
        } else {
          const nd = this.nodes[id], MR = rg.MR[KR];
          st = nd.stats(fl); used[id] = "exact";
          for (let r = 0; r < nd.nRows; r++) if (nd.op.used[r]) xr += st.M[r] * nd.invS[r] * MR[r];
        }
        b += st.b; c += st.c; X += xr;
        per.push({ id, b: st.b, c: st.c, xr });
      }
      const cp = c - X * X / Cr;
      return { b: b - X * bR / Cr, c: cp, used, per, X: [0, 0, 0], ring: 0, ringK: -1, raw: { b, c, x: X },
        bound: eps > 0 ? eps * Math.sqrt(cb / Math.max(cp, 1e-300)) : 0 };
    };
    const r = run(true);
    if (!this.ampGuard || r.bound < ENV_TARGET) return { ...r, forced: false };
    return { ...run(false), forced: true, boundBasis: r.bound };
  }

  evaluate(h) {
    const e = super.evaluate(h);
    const tot = e.pn.reduce((s, q) => s + q[1], 0);
    return { ...e, domShare: tot > 0 ? e.pn[e.dom][1] / tot : 0, pn: [] };
  }

  detail(q) {
    const d = super.detail(q);
    const st = this.stats({ lam: q.lam, beta: q.beta, psi: d.psi, radius: q.R });
    const tot = st.per.reduce((s, o) => s + o.c, 0);
    d.per = st.per.map((o) => ({ id: o.id, b: o.b, c: o.c, share: tot > 0 ? o.c / tot : 0 }));
    d.loo = this.ids.length < 2 ? [] : st.per.map((o) => {
      const rest = st.per.filter((x) => x.id !== o.id), lv = this.levelOf(rest.map((x) => x.id));
      const { bR, Cr } = this.ringTotals(rest.map((x) => x.id));
      const b = rest.reduce((s, x) => s + x.b, 0), c = rest.reduce((s, x) => s + x.c, 0), X = rest.reduce((s, x) => s + x.xr, 0);
      const up = upperLimit(b - X * bR / Cr, c - X * X / Cr, lv.lim);
      return { id: o.id, b: o.b, c: o.c, share: tot > 0 ? o.c / tot : 0, m_up_without: up.m_up, excludedAll_without: up.excludedAll, logQ_without: lv.logQ };
    });
    return { ...d, ring: 0, ringR: null, ringFreeFactor: 1 };
  }

  // 翻號空臂（同 Survey.flipLogQ）：翻號後的新息另算資料×環 b_R，再扣共用的環。擬合後殘差的「擬合」不含環（環的部分跟著殘差翻號）。
  flipLogQ(seed) {
    const B = new Float64Array(72), C = new Float64Array(72), X = new Float64Array(72);
    let F = 0, bR = 0, Cr = 0;
    const { TAU } = this.consts;
    for (const id of this.ids) {
      const nd = this.nodes[id], cs = this.catalogStats(id), a = this.ringAux(id), MR = this.ringStats(id).MR[KR];
      const fit = this.postfit(id);
      const stride = nd.kind === "astrometry" ? 2 : 1;
      const rnd = mulberry32(hashSeed(seed, id));
      const y = Float64Array.from(nd.y);
      for (let r = nd.nPseudo; r < nd.nRows; r += stride) {
        const s = rnd() < 0.5 ? -1.0 : 1.0;
        for (let j = 0; j < stride; j++) {
          const qq = r + j;
          y[qq] = nd.hasData[qq] ? fit[qq] + s * (nd.y[qq] - fit[qq]) : 0.0;
        }
      }
      const e = nd.op.apply(y);
      const w = new Float64Array(nd.nRows);
      for (let r = 0; r < nd.nRows; r++) {
        if (!nd.op.used[r]) continue;
        const sr = nd.op.s[r];
        w[r] = e[r] / sr;
        F += -Math.log(TAU) - 0.5 * e[r] * e[r] / (TAU * TAU * sr) + 0.5 * e[r] * e[r] / sr;
        bR += MR[r] * w[r];
      }
      for (let g = 0; g < 72; g++) {
        let s = 0; const M = cs.M[g];
        for (let r = 0; r < nd.nRows; r++) if (nd.op.used[r]) s += M[r] * w[r];
        B[g] += s; C[g] += cs.c[g]; X[g] += a.Xc[g];
      }
      Cr += a.Cr;
    }
    for (let g = 0; g < 72; g++) { B[g] -= X[g] * bR / Cr; C[g] -= X[g] * X[g] / Cr; }
    F += Math.log(TAU) - 0.5 * (1 - 1 / (TAU * TAU)) * bR * bR / Cr;
    const lq = logQ(B, C, F, this.consts);
    return { seed, logQ: lq, detected: lq >= this.consts.THR };
  }
}

// 同 survey.js（翻號空臂的亂數；那裡沒有匯出）
function mulberry32(a) {
  return () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
function hashSeed(seed, id) { let h = 2166136261 ^ seed; for (const ch of id) { h ^= ch.charCodeAt(0); h = Math.imul(h, 16777619); } return h >>> 0; }
