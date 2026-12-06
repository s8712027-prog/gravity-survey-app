// 上傳精靈的引擎：使用者的殘差表 → 剔除離群 → 等間距格 → 誤差重估（變異成分）→ 節點表（和內建節點同格式）。
// 算法照原模型（天文推論去中心化 v0.1，唯讀）：
//   測距（土星、火星的做法，geo_real.saturn_bins、tests/real_noise_model.saturn）：
//     每組各自剔除離群（|x − 中位數| ≥ k·1.4826·MAD）；每格平均；組內雜訊 σ_w（每點）＋格間系統差 σ_a（每格一個偏移）
//     ⇒ 每格 σ² ＝ σ_w²/n ＋ σ_a²；σ_a 取讓「加權擬合後的格殘差卡方＝自由度」的值（擬合在求根裡重做）。
//   天文定位（冥王星的做法，geo_real.pluto_nights、real_noise_model.pluto）：
//     每組、兩個分量各自剔除離群；同一組、同一 UT 日、同一測站＝一晚，先每晚平均；
//     夜內雜訊 σ_w（每點）＋夜間系統差 σ_n（每晚一個偏移）⇒ 每格 σ² ＝ σ_n²/N晚 ＋ σ_w²·Σ(1/n_j)/N晚²；
//     σ_n 逐組求「該組的格殘差卡方＝自由度份額」，固定點迭代到每組變動 < 1 km。
//   干擾參數：目標天體 6 個軌道初值＋每組一個常數偏差（只有一組時是整欄常數，和土星相同）；
//     第 2 組以後的偏差在它的資料出現前無法辨識 → 最前面加弱先驗虛擬列（偏差＝0；測距 σ＝priorBiasM 公尺，
//     定位 σ＝priorArcsec 角秒 × 該組平均距離），和原模型的冥王星、火星做法相同。
//   一格只放一組（跨組的格取點數或晚數最多的那組）。沒有資料的格：σ＝1 AU、y＝0。
import { AU_KM, AU_M, orbitOf } from "./kepler.js";
import { nodeDesign, binShift } from "./nodes.js";

export const EMPTY_SIGMA_AU = 1.0;
export const ARCSEC = Math.PI / (180 * 3600);
const OBLIQUITY_DEG = 23.4392911;                  // J2000 黃赤交角（赤經赤緯殘差 → 黃經黃緯方向）

// ── 表格解析 ──
export function parseTable(text) {
  const lines = text.replace(/^﻿/, "").split(/\r?\n/).filter((l) => l.trim() !== "" && !l.trimStart().startsWith("#"));
  if (!lines.length) return { header: [], rows: [], delim: "," };
  const cand = ["\t", ",", ";"];
  const delim = cand.map((d) => [d, lines[0].split(d).length]).sort((a, b) => b[1] - a[1])[0][1] > 1
    ? cand.map((d) => [d, lines[0].split(d).length]).sort((a, b) => b[1] - a[1])[0][0] : /\s+/;
  const split = (l) => (typeof delim === "string" ? splitQuoted(l, delim) : l.trim().split(delim)).map((s) => s.trim());
  const first = split(lines[0]);
  const hasHeader = first.some((s) => s !== "" && !Number.isFinite(Number(s)));
  const header = hasHeader ? first : first.map((_, i) => `欄 ${i + 1}`);
  const rows = (hasHeader ? lines.slice(1) : lines).map(split);
  return { header, rows, delim: typeof delim === "string" ? delim : " " };
}

function splitQuoted(line, d) {
  if (!line.includes('"')) return line.split(d);
  const out = [];
  let cur = "", q = false;
  for (let i = 0; i < line.length; i++) {
    const ch = line[i];
    if (ch === '"') { if (q && line[i + 1] === '"') { cur += '"'; i++; } else q = !q; }
    else if (ch === d && !q) { out.push(cur); cur = ""; }
    else cur += ch;
  }
  out.push(cur);
  return out;
}

// ── 時間 ──
export function jdOfYear(yr) { return 2451545.0 + (yr - 2000.0) * 365.25; }
export function timeOf(v, unit) {
  if (unit === "iso") {
    const ms = Date.parse(/[zZ]|[+-]\d\d:?\d\d$/.test(v) ? v : `${v}Z`);
    if (!Number.isFinite(ms)) return null;
    const jd = ms / 86400000 + 2440587.5;
    return { year: 2000.0 + (jd - 2451545.0) / 365.25, jd };
  }
  const x = Number(v);
  if (!Number.isFinite(x)) return null;
  if (unit === "jd") return { year: 2000.0 + (x - 2451545.0) / 365.25, jd: x };
  if (unit === "mjd") return { year: 2000.0 + (x + 2400000.5 - 2451545.0) / 365.25, jd: x + 2400000.5 };
  return { year: x, jd: jdOfYear(x) };
}

// ── 小工具 ──
function median(a) {
  const s = Float64Array.from(a).sort();
  const n = s.length;
  return n % 2 ? s[(n - 1) / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
}
function mean(a) { let s = 0; for (const x of a) s += x; return s / a.length; }
// 原模型 R1 的剔除：整體中位數 ±k×1.4826×MAD（cleanRule＝"raw"）。天體測量的預設；測距只在對拍內建節點時用。
function madKeep(x, k) {
  const med = median(x);
  const s = 1.4826 * median(x.map((v) => Math.abs(v - med)));
  return x.map((v) => Math.abs(v - med) < k * s);
}

// 段內剔除（測距的預設，段 2 補 2 使用者選的）：每一點取同組、前後 W 年內的點（含自己；超過 maxN 點時取時間最近的 maxN 點），
// Theil–Sen 直線（成對斜率的中位數；時間相同的對不算），在自己的時間的殘差；
// 所有殘差合併取中位數與 MAD，±k×1.4826×MAD 以外剔除；窗內不足 minN 點的不判（留下）。
// 為什麼：原規則拿整體中位數當基準，訊號強時把訊號最大的那幾個月整段剔掉（tools/check_rejection_rules.mjs）；
// 段內只和幾天內的點比，平滑的訊號在幾天內幾乎是直線，不會被剔。代價：和前後幾天都沒有別的點比的孤立整段偏移不剔，
// 交給月間系統差去吸收（土星範例表 σ_a 4.09 → 7.07 m）。
// 天體測量不用它（使用者選「依資料種類分」）：冥王星範例表一半的點前後 5 天內不足 3 點、不判，3,121 角秒的壞點留下；
// 窗內只有 2–3 點時參考直線含自己，自己就是中位數、殘差被拉成 0。天體測量的訊號遠小於資料離散
// （100 AU、1 地球質量最大 0.61 角秒，離散 0.2–0.7 角秒），原規則在這裡不會整段剔掉訊號（tools/check_astrometry_rule.mjs）。
function localResiduals(t, x, W, maxN, minN) {
  const n = t.length, order = [...t.keys()].sort((a, b) => t[a] - t[b] || a - b), r = new Array(n).fill(null);
  let lo = 0, hi = 0;
  for (let q = 0; q < n; q++) {
    const i = order[q];
    while (t[order[lo]] < t[i] - W) lo++;
    while (hi < n && t[order[hi]] <= t[i] + W) hi++;
    let nb = order.slice(lo, hi);
    if (nb.length > maxN) nb = nb.sort((a, b) => Math.abs(t[a] - t[i]) - Math.abs(t[b] - t[i]) || t[a] - t[b] || a - b).slice(0, maxN);
    if (nb.length < minN) continue;
    const sl = [];
    for (let a = 0; a < nb.length; a++) for (let b = a + 1; b < nb.length; b++) {
      const dt = t[nb[b]] - t[nb[a]];
      if (dt !== 0) sl.push((x[nb[b]] - x[nb[a]]) / dt);
    }
    const slope = sl.length ? median(sl) : 0;
    r[i] = x[i] - median(nb.map((j) => x[j] - slope * (t[j] - t[i])));
  }
  return r;
}
function localKeep(t, x, k, W, maxN, minN) {
  const r = localResiduals(t, x, W, maxN, minN), v = r.filter((z) => z !== null);
  if (!v.length) return { keep: r.map(() => true), judged: r.map(() => false) };
  const med = median(v), s = 1.4826 * median(v.map((z) => Math.abs(z - med)));
  return { keep: r.map((z) => z === null || !(s > 0) || Math.abs(z - med) < k * s), judged: r.map((z) => z !== null) };
}

// scipy.optimize.brentq（同一個演算法、同樣的預設容差）
export function brentq(f, xa, xb, xtol = 2e-12, rtol = 8.881784197001252e-16, maxiter = 100) {
  let xpre = xa, xcur = xb, xblk = 0, fblk = 0, spre = 0, scur = 0;
  let fpre = f(xpre), fcur = f(xcur);
  if (fpre * fcur > 0) throw new Error("brentq：區間兩端同號");
  if (fpre === 0) return xpre;
  if (fcur === 0) return xcur;
  for (let i = 0; i < maxiter; i++) {
    if (fpre !== 0 && fcur !== 0 && Math.sign(fpre) !== Math.sign(fcur)) { xblk = xpre; fblk = fpre; spre = scur = xcur - xpre; }
    if (Math.abs(fblk) < Math.abs(fcur)) { xpre = xcur; xcur = xblk; xblk = xpre; fpre = fcur; fcur = fblk; fblk = fpre; }
    const delta = (xtol + rtol * Math.abs(xcur)) / 2;
    const sbis = (xblk - xcur) / 2;
    if (fcur === 0 || Math.abs(sbis) < delta) return xcur;
    if (Math.abs(spre) > delta && Math.abs(fcur) < Math.abs(fpre)) {
      let stry;
      if (xpre === xblk) stry = -fcur * (xcur - xpre) / (fcur - fpre);
      else {
        const dpre = (fpre - fcur) / (xpre - xcur), dblk = (fblk - fcur) / (xblk - xcur);
        stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
      }
      if (2 * Math.abs(stry) < Math.min(Math.abs(spre), 3 * Math.abs(sbis) - delta)) { spre = scur; scur = stry; }
      else { spre = sbis; scur = sbis; }
    } else { spre = sbis; scur = sbis; }
    xpre = xcur; fpre = fcur;
    xcur += Math.abs(scur) > delta ? scur : (sbis > 0 ? delta : -delta);
    fcur = f(xcur);
  }
  return xcur;
}

// 根在 [0, hi]：f(0) ≤ 0 → 0；否則從 hi 往上放大到變號再求根
function rootFromZero(f, hi) {
  if (f(0) <= 0) return 0;
  let b = hi;
  while (f(b) > 0) { b *= 10; if (b > 1e12) throw new Error("誤差重估：找不到讓卡方等於自由度的系統差"); }
  return brentq(f, 0, b);
}

// 加權最小平方的殘差 y − Aβ（Householder QR；先把欄縮放成單位長度；全零欄略過）
export function wlsResidual(A, n, p, y, w) {
  const cols = [];
  for (let c = 0; c < p; c++) { let nz = false; for (let r = 0; r < n; r++) if (A[r * p + c] !== 0) { nz = true; break; } if (nz) cols.push(c); }
  const q = cols.length;
  const M = new Float64Array(n * q), b = new Float64Array(n), scale = new Float64Array(q);
  for (let r = 0; r < n; r++) { const sw = Math.sqrt(w[r]); b[r] = y[r] * sw; for (let j = 0; j < q; j++) M[r * q + j] = A[r * p + cols[j]] * sw; }
  for (let j = 0; j < q; j++) { let s = 0; for (let r = 0; r < n; r++) s += M[r * q + j] ** 2; scale[j] = Math.sqrt(s) || 1; for (let r = 0; r < n; r++) M[r * q + j] /= scale[j]; }
  const v = new Float64Array(n);
  for (let k = 0; k < q; k++) {
    let nrm = 0;
    for (let r = k; r < n; r++) nrm += M[r * q + k] ** 2;
    nrm = Math.sqrt(nrm);
    if (nrm === 0) continue;
    const alpha = M[k * q + k] > 0 ? -nrm : nrm;
    let vn = 0;
    for (let r = k; r < n; r++) { v[r] = M[r * q + k] - (r === k ? alpha : 0); vn += v[r] * v[r]; }
    if (vn === 0) continue;
    for (let j = k; j < q; j++) {
      let s = 0; for (let r = k; r < n; r++) s += v[r] * M[r * q + j];
      const f = 2 * s / vn; for (let r = k; r < n; r++) M[r * q + j] -= f * v[r];
    }
    let s = 0; for (let r = k; r < n; r++) s += v[r] * b[r];
    const f = 2 * s / vn; for (let r = k; r < n; r++) b[r] -= f * v[r];
  }
  const beta = new Float64Array(q);
  for (let k = q - 1; k >= 0; k--) {
    let s = b[k]; for (let j = k + 1; j < q; j++) s -= M[k * q + j] * beta[j];
    beta[k] = s / M[k * q + k];
  }
  const res = new Float64Array(n);
  for (let r = 0; r < n; r++) { let s = 0; for (let j = 0; j < q; j++) s += A[r * p + cols[j]] * beta[j] / scale[j]; res[r] = y[r] - s; }
  return res;
}

// ── 主函式 ──
// input：{ id, kind:"ranging"|"astrometry", body, label, step, arc0?, nEpochs?, cleanK?, priorBiasM?, priorArcsec?, groupOrder?,
//          points:[{ year, jd, group, station, clean:[…], val:[…], dist_km?, sigma? }], noise?（給定就不估，直接建表），
//          errors?:"reestimate"（預設）|"given", timeCorrection?（預設 true）, cleanRule?:"local"|"raw"（預設：測距 local、天體測量 raw）, cleanWindowDays?（預設 5）, cleanMaxN?（50）, cleanMinN?（3） }
//   cleanRule＝"raw"：原模型 R1 的剔除（整體中位數；天體測量的預設，測距用它只為了對拍內建節點）；"local"：段內剔除（見 localKeep）。
//   errors＝"given"：照使用者的誤差欄建表，不重估（每點獨立：每格 σ² ＝ 1 ÷ Σ 1/σᵢ²）；每一點都要有正的誤差。
//     每格的值也改用加權平均（權重 1/σᵢ²），和每格 σ 的公式一致；重估模式照舊用不加權的平均。
//     仍會試著重估一次（做得到的話），只拿來和誤差欄比較、提醒低估；節點用的是誤差欄。
//   兩種模式都多記一欄 spec.dt_moments：每列 [E dt, E dt², E dt³, E dt⁴]，dt＝各點時間減格心（年），權重和那一列的平均相同
//     （段 2 補 用的 dt_years 就是第一項）。段 2 補 2 起節點（nodes.js）用它把軌道欄和訊號換成「格內各點時間的平均」
//     （5 點 4 次插值），偵測、讀出、擬合優度用同一個模型；重估雜訊時的軌道欄也做同樣的修正。
//     timeCorrection:false 時不記這一欄、不修正（＝原模型的格心近似；只為了對拍內建節點，tests/upload.test.mjs）。
//     為什麼要有這個選項：重估時只擬合軌道和偏差，沒解釋到的平滑訊號會被當成格間系統差吃掉（tools/check_upload_masking.mjs）。
//   測距：val＝[殘差 m]、clean＝[同值]；定位：val＝[黃經方向 km, 黃緯方向 km]、clean＝[剔除用的兩個分量]。
export function buildUploadedNode(input) {
  const kind = input.kind, step = input.step ?? (kind === "ranging" ? 1 / 12 : 0.25);
  const k = input.cleanK ?? 3.5;
  const pts = input.points;
  if (!pts.length) throw new Error("表格沒有可用的列");
  const groups = input.groupOrder ?? [...new Set(pts.map((p) => p.group))];
  const nComp = kind === "ranging" ? 1 : 2;
  // 剔除離群：每組、每個分量
  const rule = input.cleanRule ?? (kind === "ranging" ? "local" : "raw"), Wd = input.cleanWindowDays ?? 5, maxN = input.cleanMaxN ?? 50, minN = input.cleanMinN ?? 3;
  if (rule !== "local" && rule !== "raw") throw new Error(`不認得的剔除規則：${rule}`);
  const keep = pts.map(() => true), judged = pts.map(() => rule === "raw");
  for (const g of groups) {
    const idx = pts.map((p, i) => (p.group === g ? i : -1)).filter((i) => i >= 0);
    for (let c = 0; c < nComp; c++) {
      const xs = idx.map((i) => pts[i].clean[c]);
      if (rule === "raw") {
        const ok = madKeep(xs, k);
        idx.forEach((i, j) => { if (!ok[j]) keep[i] = false; });
      } else {
        const L = localKeep(idx.map((i) => pts[i].year), xs, k, Wd / 365.25, maxN, minN);
        idx.forEach((i, j) => { if (!L.keep[j]) keep[i] = false; if (L.judged[j]) judged[i] = true; });
      }
    }
  }
  const kept = pts.filter((_, i) => keep[i]);
  if (input.errors === "given") {
    const bad = kept.findIndex((p) => !(p.sigma > 0 && Number.isFinite(p.sigma)));
    if (bad >= 0) throw new Error("「照我的誤差欄」需要每一點都有正的誤差值（有的列誤差欄是空的、0 或讀不到）");
  }
  const years = kept.map((p) => p.year);
  const arc0 = input.arc0 ?? Math.floor(Math.min(...years) / step + 0.5) * step;
  const nEp = input.nEpochs ?? Math.floor((Math.max(...years) - arc0) / step + 0.5) + 1;
  const spec = { id: input.id, kind, body: input.body, arc0, step, n_epochs: nEp, label: input.label };
  const geo = nodeDesign(spec);
  const binOf = (yr) => Math.floor((yr - arc0) / step + 0.5);
  const common = { rejected: pts.length - kept.length, n_points: pts.length, groups, arc0, step, n_epochs: nEp,
    clean: { rule, k, ...(rule === "local" ? { window_days: Wd, max_n: maxN, min_n: minN, unjudged: judged.filter((v) => !v).length } : {}),
      rejected_index: keep.flatMap((v, i) => (v ? [] : [i])) } };
  return kind === "ranging" ? ranging(input, spec, geo, kept, groups, binOf, common)
    : astrometry(input, spec, geo, kept, groups, binOf, common);
}

function ranging(input, spec, geo, kept, groups, binOf, common) {
  const nEp = spec.n_epochs, G = groups.length;
  // 每格：先找多數組，只放那一組的點
  const cnt = Array.from({ length: nEp }, () => new Map());
  let outside = 0;
  for (const p of kept) {
    const b = binOf(p.year);
    if (b < 0 || b >= nEp) { outside++; continue; }
    cnt[b].set(p.group, (cnt[b].get(p.group) || 0) + 1);
  }
  const gOf = cnt.map((m) => { let best = null, bn = 0; for (const g of groups) if ((m.get(g) || 0) > bn) { bn = m.get(g); best = g; } return best; });
  const n = new Int32Array(nEp), sm = new Float64Array(nEp), ss = new Float64Array(nEp), sInv = new Float64Array(nEp);
  const st = new Float64Array(nEp), swv = new Float64Array(nEp), swt = new Float64Array(nEp);
  const sM = Array.from({ length: nEp }, () => [0, 0, 0, 0]), swM = Array.from({ length: nEp }, () => [0, 0, 0, 0]);   // Σ dt^k、Σ w dt^k
  const addM = (acc, d, w) => { let v = w; for (let k = 0; k < 4; k++) { v *= d; acc[k] += v; } };
  for (const p of kept) { const b = binOf(p.year); if (b >= 0 && b < nEp && p.group === gOf[b]) { n[b]++; sm[b] += p.val[0]; st[b] += p.year; addM(sM[b], p.year - geo.epochs[b], 1); } }
  const meanM = Array.from(sm, (s, b) => (n[b] > 0 ? s / Math.max(n[b], 1) : 0));
  for (const p of kept) {
    const b = binOf(p.year);
    if (b >= 0 && b < nEp && p.group === gOf[b]) {
      ss[b] += (p.val[0] - meanM[b]) ** 2;
      if (p.sigma > 0) { const w = 1 / (p.sigma * p.sigma); sInv[b] += w; swv[b] += w * p.val[0]; swt[b] += w * p.year; addM(swM[b], p.year - geo.epochs[b], w); }
    }
  }
  const has = Array.from(n, (x) => x > 0);
  const gi = gOf.map((g) => (g === null ? -1 : groups.indexOf(g)));
  // 格內時間（不加權，重估用的平均同一種權重）：軌道欄修正到每格真正的時間
  const tc = input.timeCorrection !== false;
  const momU = sM.map((m, b) => (n[b] > 0 ? m.map((v) => v / n[b]) : [0, 0, 0, 0]));
  const a6 = (b, c) => geo.A6[b * 6 + c] + (tc && n[b] > 0 ? binShift((k) => geo.A6[k * 6 + c], b, momU[b], 0, 1, nEp, spec.step) : 0);
  // 組內雜訊
  const sw = groups.map((_, j) => {
    let a = 0, d = 0;
    for (let b = 0; b < nEp; b++) if (gi[b] === j && n[b] >= 2) { a += ss[b]; d += n[b] - 1; }
    return d > 0 ? Math.sqrt(a / d) : NaN;
  });
  // 擬合用的列（公尺單位）：有資料的格 ＋ 第 2 組以後的先驗列
  const single = G === 1;
  const p = 6 + G;
  const rowsB = [];
  for (let b = 0; b < nEp; b++) if (has[b]) rowsB.push(b);
  const priorM = input.priorBiasM ?? 10.0;
  const priorRows = single ? [] : groups.slice(1).map((_, j) => j + 1);
  const nFit = rowsB.length + priorRows.length;
  const Afit = new Float64Array(nFit * p), yfit = new Float64Array(nFit);
  rowsB.forEach((b, r) => {
    for (let c = 0; c < 6; c++) Afit[r * p + c] = a6(b, c) * AU_M;
    Afit[r * p + 6 + (single ? 0 : gi[b])] = 1.0;
    yfit[r] = meanM[b];
  });
  priorRows.forEach((j, t) => { Afit[(rowsB.length + t) * p + 6 + j] = 1.0; });
  const dof = rowsB.length - p;
  const given = input.errors === "given";
  let noise = input.noise;
  let est = null;
  const reestimate = () => {
    for (let j = 0; j < G; j++) if (!Number.isFinite(sw[j])) throw new Error(`「${groups[j]}」這一組每格都只有一點，估不出組內雜訊`);
    const sa = new Float64Array(G);
    const wOf = (saV) => {
      const w = new Float64Array(nFit);
      rowsB.forEach((b, r) => { const j = gi[b]; w[r] = 1 / (sw[j] ** 2 / n[b] + saV[j] ** 2); });
      priorRows.forEach((_, t) => { w[rowsB.length + t] = 1 / (priorM * priorM); });
      return w;
    };
    const chi2Group = (saV, j) => {
      const w = wOf(saV);
      const r = wlsResidual(Afit, nFit, p, yfit, w);
      let s = 0, m = 0;
      rowsB.forEach((b, t) => { if (gi[b] === j) { s += w[t] * r[t] * r[t]; m++; } });
      return { s, m };
    };
    let iters = 0;
    for (; iters < 50; iters++) {
      let moved = 0;
      for (let j = 0; j < G; j++) {
        const dofJ = single ? dof : chi2Group(sa, j).m * (1 - p / rowsB.length);
        const f = (x) => { const v = Float64Array.from(sa); v[j] = x; return chi2Group(v, j).s - dofJ; };
        const nv = rootFromZero(f, 200.0);
        moved = Math.max(moved, Math.abs(nv - sa[j]));
        sa[j] = nv;
      }
      if (single || moved < 1e-6) break;
    }
    const chi2zero = (() => { const z = new Float64Array(G); let s = 0; for (let j = 0; j < G; j++) s += chi2Group(z, j).s; return s; })();
    noise = { sigma_w: Array.from(sw), sigma_sys: Array.from(sa), scale: 1.0 };
    est = { dof, chi2_at_zero_sys: chi2zero, iterations: iters + 1 };
  };
  if (!noise) {
    if (!given) reestimate();
    else { try { reestimate(); } catch (e) { noise = null; est = { error: e.message }; } }
  }
  // 節點表（AU）
  const A = [], sigma = [], y = [], before = [], reest = [], mom = [];
  for (let b = 0; b < nEp; b++) {
    const row = Array.from(geo.A6.subarray(b * 6, b * 6 + 6));
    for (let j = 0; j < G; j++) row.push(single ? 1.0 / AU_M * 1.0 : (gi[b] === j ? 1.0 / AU_M : 0.0));
    A.push(row);
    if (has[b]) {
      const j = gi[b];
      const sRe = noise ? noise.scale * Math.sqrt(noise.sigma_w[j] ** 2 / Math.max(n[b], 1) + noise.sigma_sys[j] ** 2) : null;
      sigma.push((given ? 1 / Math.sqrt(sInv[b]) : sRe) / AU_M);
      y.push((given ? swv[b] / sInv[b] : meanM[b]) / AU_M);
      mom.push(given ? swM[b].map((v) => v / sInv[b]) : momU[b]);
      before.push(sInv[b] > 0 ? 1 / Math.sqrt(sInv[b]) : null);
      reest.push(sRe);
    } else { sigma.push(EMPTY_SIGMA_AU); y.push(0.0); mom.push([0, 0, 0, 0]); }
  }
  const pre = priorRows.map((j) => { const r = new Array(p).fill(0); r[6 + j] = 1.0 / AU_M; return r; });
  const npz = pre.length;
  const yrs = Array.from(geo.epochs);
  Object.assign(spec, {
    n_pseudo: npz, rows_per_epoch: 1,
    years: [...new Array(npz).fill(yrs[0]), ...yrs], A: [...pre, ...A],
    sigma: [...new Array(npz).fill(priorM / AU_M), ...sigma], y: [...new Array(npz).fill(0.0), ...y],
    has_data: [...new Array(npz).fill(false), ...has],
    ...(tc ? { dt_moments: [...Array.from({ length: npz }, () => [0, 0, 0, 0]), ...mom] } : {}),
  });
  const after = [];
  for (let b = 0; b < nEp; b++) if (has[b]) after.push(sigma[b] * AU_M);
  return { spec, noise, estimate: est, report: { ...common, unit: "m", errors: given ? "given" : "reestimate", outside_grid: outside, bins_with_data: rowsB.length,
    per_bin: { n: Array.from(n), group: gOf, mean_m: meanM }, sigma_before_m: before.filter((x) => x !== null).length ? before : null, sigma_after_m: after,
    sigma_reestimated_m: given && noise ? reest : null } };
}

function astrometry(input, spec, geo, kept, groups, binOf, common) {
  const nEp = spec.n_epochs, G = groups.length;
  // 每晚：同一組、同一 UT 日、同一測站；照第一次出現的順序，再依日期穩定排序
  const nightMap = new Map();
  for (const p of kept) {
    const key = `${p.group}\u0000${Math.floor(p.jd - 0.5)}\u0000${p.station ?? ""}`;
    if (!nightMap.has(key)) nightMap.set(key, { group: p.group, day: Math.floor(p.jd - 0.5), pts: [] });
    nightMap.get(key).pts.push(p);
  }
  const nights = [...nightMap.values()].sort((a, b) => a.day - b.day).map((nt) => {
    const lam = nt.pts.map((p) => p.val[0]), bet = nt.pts.map((p) => p.val[1]);
    const ml = mean(lam), mb = mean(bet);
    let sl = 0, sb = 0; for (let i = 0; i < lam.length; i++) { sl += (lam[i] - ml) ** 2; sb += (bet[i] - mb) ** 2; }
    const dists = nt.pts.map((p) => p.dist_km).filter((d) => Number.isFinite(d));
    let sInv = 0, wl = 0, wb = 0, wt = 0;
    for (const p of nt.pts) if (p.sigma > 0) { const w = 1 / (p.sigma * p.sigma); sInv += w; wl += w * p.val[0]; wb += w * p.val[1]; wt += w * p.year; }
    return { group: nt.group, year: mean(nt.pts.map((p) => p.year)), n: nt.pts.length, lam_km: ml, beta_km: mb, ss_lam: sl, ss_beta: sb,
      dist_km: dists.length ? mean(dists) : NaN, sInv, wl, wb, wt, pts: nt.pts };
  });
  const sw = groups.map((g) => {
    const N = nights.filter((nt) => nt.group === g);
    let s = 0, d = 0; for (const nt of N) { s += nt.ss_lam + nt.ss_beta; d += 2 * (nt.n - 1); }
    return d > 0 ? Math.sqrt(s / d) : NaN;
  });
  // 每格（季）：多數組的晚
  const qOf = nights.map((nt) => binOf(nt.year));
  const quarters = [];
  const quarterGroup = new Array(nEp).fill(null);
  let outside = 0;
  for (const q of qOf) if (q < 0 || q >= nEp) outside++;
  const byQ = Array.from({ length: nEp }, () => []);
  qOf.forEach((q, i) => { if (q >= 0 && q < nEp) byQ[q].push(i); });
  let ties = 0;
  for (let q = 0; q < nEp; q++) {
    let idx = byQ[q];
    if (!idx.length) continue;
    const c = new Map(); for (const i of idx) c.set(nights[i].group, (c.get(nights[i].group) || 0) + 1);
    let best = null, bn = 0; for (const g of groups) { const v = c.get(g) || 0; if (v > bn) { bn = v; best = g; } else if (v === bn && v > 0) ties++; }
    idx = idx.filter((i) => nights[i].group === best);
    quarterGroup[q] = best;
    quarters.push({ q, group: best, gi: groups.indexOf(best), Nn: idx.length, inv_n: idx.reduce((s, i) => s + 1.0 / nights[i].n, 0),
      lam: mean(idx.map((i) => nights[i].lam_km)), beta: mean(idx.map((i) => nights[i].beta_km)),
      dist: mean(idx.map((i) => nights[i].dist_km)), sInv: idx.reduce((s, i) => s + nights[i].sInv, 0),
      year: mean(idx.map((i) => nights[i].year)), wl: idx.reduce((s, i) => s + nights[i].wl, 0), wb: idx.reduce((s, i) => s + nights[i].wb, 0),
      wt: idx.reduce((s, i) => s + nights[i].wt, 0),
      // 格內時間動差（時間修正用）：不加權＝各晚平均時間離格心的 1–4 次方平均；加權＝各點 Σ w dt^k ÷ Σ w
      mom: [1, 2, 3, 4].map((k) => mean(idx.map((i) => (nights[i].year - geo.epochs[q]) ** k))),
      wmom: (() => { const a = [0, 0, 0, 0]; let sw = 0;
        for (const i of idx) for (const p of nights[i].pts) if (p.sigma > 0) { const w = 1 / (p.sigma * p.sigma), d = p.year - geo.epochs[q]; sw += w; let v = w; for (let k = 0; k < 4; k++) { v *= d; a[k] += v; } }
        return sw > 0 ? a.map((v) => v / sw) : a; })() });
  }
  const p = 6 + 2 * G;
  const arcsecPrior = input.priorArcsec ?? 1.0;
  // 格內時間（不加權，重估用的平均同一種權重）：軌道欄修正到每格真正的時間
  const tc = input.timeCorrection !== false;
  const qMom = new Map(quarters.map((Q) => [Q.q, Q.mom]));
  const a6 = (r, c) => geo.A6[r * 6 + c] + (tc && qMom.has(r >> 1) ? binShift((k) => geo.A6[k * 6 + c], r, qMom.get(r >> 1), 0, 2, nEp, spec.step) : 0);
  // 擬合（km 單位）
  const nData = 2 * quarters.length;
  const rows = [], yv = [], fidx = [];
  for (const Q of quarters) for (let comp = 0; comp < 2; comp++) {
    const a = new Float64Array(p);
    for (let c = 0; c < 6; c++) a[c] = a6(2 * Q.q + comp, c) * AU_KM;
    a[6 + 2 * Q.gi + comp] = 1.0;
    rows.push(a); yv.push(comp ? Q.beta : Q.lam); fidx.push(Q.gi);
  }
  const priorFit = [];
  for (let j = 1; j < G; j++) {
    const dq = quarters.filter((Q) => Q.gi === j).map((Q) => Q.dist);
    const dist = dq.length ? mean(dq) : NaN;
    for (let comp = 0; comp < 2; comp++) priorFit.push({ col: 6 + 2 * j + comp, sig: arcsecPrior * ARCSEC * dist });
  }
  const nFit = nData + priorFit.length;
  const Afit = new Float64Array(nFit * p), yfit = new Float64Array(nFit);
  rows.forEach((a, r) => { Afit.set(a, r * p); yfit[r] = yv[r]; });
  priorFit.forEach((pr, t) => { Afit[(nData + t) * p + pr.col] = 1.0; });
  const Nn = rows.map((_, r) => quarters[r >> 1].Nn), invn = rows.map((_, r) => quarters[r >> 1].inv_n);
  const given = input.errors === "given";
  let noise = input.noise, est = null;
  const reestimate = () => {
    for (let j = 0; j < G; j++) if (!Number.isFinite(sw[j])) throw new Error(`「${groups[j]}」這一組每晚都只有一點，估不出夜內雜訊`);
    let sn = new Float64Array(G);
    const weights = (s) => rows.map((_, r) => 1 / (s[fidx[r]] ** 2 / Nn[r] + sw[fidx[r]] ** 2 * invn[r] / Nn[r] ** 2));
    const fitRes = (s) => {
      const w = new Float64Array(nFit);
      weights(s).forEach((x, r) => { w[r] = x; });
      priorFit.forEach((pr, t) => { w[nData + t] = 1 / (pr.sig * pr.sig); });
      return wlsResidual(Afit, nFit, p, yfit, w).subarray(0, nData);
    };
    let it = 0;
    for (; it < 20; it++) {
      const r = fitRes(sn);
      const nw = new Float64Array(G);
      for (let j = 0; j < G; j++) {
        const m = fidx.map((f) => f === j);
        const mc = m.filter(Boolean).length;
        const dofJ = mc - p * mc / nData;
        const f = (s) => { let t = 0; for (let q = 0; q < nData; q++) if (m[q]) t += r[q] ** 2 / (s * s / Nn[q] + sw[j] ** 2 * invn[q] / Nn[q] ** 2); return t - dofJ; };
        nw[j] = f(0) <= 0 ? 0 : brentq(f, 0, 1e7);
      }
      const done = groups.every((_, j) => Math.abs(nw[j] - sn[j]) < 1.0);
      sn = nw;
      if (done) break;
    }
    noise = { sigma_w: Array.from(sw), sigma_sys: Array.from(sn), scale: 1.0 };
    est = { iterations: it + 1, dof: nData - p };
  };
  if (!noise) {
    if (!given) reestimate();
    else { try { reestimate(); } catch (e) { noise = null; est = { error: e.message }; } }
  }
  // 節點表
  const A = [], sigma = [], y = [], has = [], before = [], reest = [], mom = [];
  const quarterByQ = new Map(quarters.map((Q) => [Q.q, Q]));
  for (let q = 0; q < nEp; q++) {
    const Q = quarterByQ.get(q);
    for (let comp = 0; comp < 2; comp++) {
      const row = Array.from(geo.A6.subarray((2 * q + comp) * 6, (2 * q + comp) * 6 + 6));
      for (let j = 0; j < 2 * G; j++) row.push(Q && j === 2 * Q.gi + comp ? 1.0 / AU_KM : 0.0);
      A.push(row);
      if (Q) {
        const j = Q.gi;
        const sRe = noise ? Math.sqrt(noise.scale ** 2 * (noise.sigma_sys[j] ** 2 / Q.Nn + noise.sigma_w[j] ** 2 * Q.inv_n / Q.Nn ** 2)) : null;
        sigma.push((given ? 1 / Math.sqrt(Q.sInv) : sRe) / AU_KM); has.push(true);
        y.push((given ? (comp ? Q.wb : Q.wl) / Q.sInv : (comp ? Q.beta : Q.lam)) / AU_KM);
        mom.push(given ? Q.wmom : Q.mom);
        before.push(Q.sInv > 0 ? 1 / Math.sqrt(Q.sInv) : null);
        reest.push(sRe);
      } else { sigma.push(EMPTY_SIGMA_AU); y.push(0.0); has.push(false); mom.push([0, 0, 0, 0]); }
    }
  }
  const pre = [], preSig = [];
  for (let j = 1; j < G; j++) {
    const dn = nights.filter((nt) => nt.group === groups[j]).map((nt) => nt.dist_km);
    const dist = dn.length ? mean(dn) : NaN;
    for (let comp = 0; comp < 2; comp++) {
      const r = new Array(p).fill(0); r[6 + 2 * j + comp] = 1.0 / AU_KM;
      pre.push(r); preSig.push(arcsecPrior * ARCSEC * dist / AU_KM);
    }
  }
  const npz = pre.length;
  const yrs = Array.from(geo.epochs).flatMap((v) => [v, v]);
  Object.assign(spec, {
    n_pseudo: npz, rows_per_epoch: 2,
    years: [...new Array(npz).fill(yrs[0]), ...yrs], A: [...pre, ...A], sigma: [...preSig, ...sigma],
    y: [...new Array(npz).fill(0.0), ...y], has_data: [...new Array(npz).fill(false), ...has],
    ...(tc ? { dt_moments: [...Array.from({ length: npz }, () => [0, 0, 0, 0]), ...mom] } : {}),
  });
  const after = [];
  sigma.forEach((s, i) => { if (has[i] && i % 2 === 0) after.push(s * AU_KM); });
  return { spec, noise, estimate: est, report: { ...common, unit: "km", errors: given ? "given" : "reestimate", outside_grid: outside, n_nights: nights.length,
    quarters_with_data: quarters.length, majority_ties: ties, quarter_group: quarterGroup, sigma_before_km: before.some((x) => x !== null) ? before : null,
    sigma_after_km: after, sigma_reestimated_km: given && noise ? reest.filter((_, i) => i % 2 === 0) : null } };
}

// 天文定位：赤經赤緯殘差（Δα·cosδ、Δδ，角秒）或黃經黃緯殘差（Δλ·cosβ、Δβ，角秒）→ 模型方向的橫向位移（km）。
// 方向與距離用 App 內建的克卜勒軌道（地心）；原模型用 DE440，兩者的差別在對拍裡量。
export function arcsecToKm(body, year, d1, d2, frame) {
  const tgt = orbitOf(body), earth = orbitOf("Earth");
  const a = new Float64Array(6), e = new Float64Array(6);
  tgt.state(year - 2000.0, a); earth.state(year - 2000.0, e);
  const s = [a[0] - e[0], a[1] - e[1], a[2] - e[2]];
  const dist = Math.hypot(s[0], s[1], s[2]);
  const sh = s.map((x) => x / dist);
  const el = unit([-sh[1], sh[0], 0.0]);
  const eb = cross(sh, el);
  let lam, bet;
  if (frame === "ecliptic") { lam = d1; bet = d2; }
  else {
    const eps = OBLIQUITY_DEG * Math.PI / 180;
    const zeq = [0, Math.sin(eps), Math.cos(eps)];           // 赤道北極在黃道座標（赤道 → 黃道：繞 x 軸轉 +ε）
    const ea = unit(cross(zeq, sh)), ed = cross(sh, ea);
    const v = [0, 1, 2].map((k) => d1 * ea[k] + d2 * ed[k]);
    lam = dot(v, el); bet = dot(v, eb);
  }
  const km = dist * AU_KM * ARCSEC;
  return { lam_km: lam * km, beta_km: bet * km, dist_km: dist * AU_KM };
}
function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
function dot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
function unit(v) { const n = Math.hypot(v[0], v[1], v[2]); return v.map((x) => x / n); }
