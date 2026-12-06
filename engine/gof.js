// 擬合優度（第 2 段收尾加的檢查）：扣掉干擾參數（軌道初值、各組偏差）、再扣掉一個攝動體範本（質量自由）之後，
// 殘差的 χ² ÷ 自由度。用在「照我的誤差欄、不重估」的上傳節點：
//   - 有偵測、而且是真的攝動體 → 扣掉候選方向中最能解釋的範本後，殘差回到誤差欄的大小，比值接近 1；
//   - 誤差欄漏了系統差（月與月之間的隨機偏移）→ 一個平滑的範本解釋不掉，比值仍遠大於 1。
// 翻號空臂和「重估 ÷ 誤差欄」都分不開這兩種情況（兩者都是多出來的殘差功率；tools/check_upload_given.mjs 實測）。
// 做法：所有有資料的列＋先驗虛擬列，權重 1/σ²，加權最小平方（全段一次擬合，不是新息的因果化擬合；只當診斷）。
// 格內時間修正：段 2 補 起在這裡做（軌道 6 欄和範本加「斜率 × dt」）；段 2 補 2 起改由節點本身做（nodes.js 的 timeShift），
//   偵測引擎、讀出和這裡用同一個模型，這裡不再重複修正（node.A 和 node.signal 已經修正過）。
// 用哪個範本（段 2 補 2）：讀出列出的候選（主方向、存活的鏡像與對蹠、其他）各算一次、取最小（worker.js）。
//   只扣主方向時，單一測距節點的主方向常落在真值的對蹠雙胞胎：引擎的似然比只差 1.6，全段擬合卻差很多，真訊號會被誤報。
import { wlsResidual } from "./upload.js";
import { fleetOf } from "./geometry.js";

// 讀出列出的候選方向（主方向、存活的鏡像與對蹠、其他）→ 擬合優度要試的假說；沒偵測或讀出不是 ok 時是空的
export function gofCandidates(ro, R) {
  const hs = [];
  if (!ro || !ro.detected || ro.status !== "ok") return hs;
  for (const [name, c] of [["primary", ro.primary], ["mirror", ro.mirror && ro.mirror.listed ? ro.mirror : null],
    ["antipode", ro.antipode && ro.antipode.listed ? ro.antipode : null], ["other", ro.other || null]])
    if (c) hs.push({ name, lam: c.lam, beta: c.beta, psi: c.psi, radius: R });
  return hs;
}

// 把關：只扣干擾參數一次；有候選時每個候選各扣一次範本，取比值最小的。fail＝（有候選？最小的：只扣干擾的）超過 99% 上界
export function gofGuard(node, hs = []) {
  const nuis = goodnessOfFit(node);
  let tmpl = null, which = null;
  for (const h of hs) {
    const g = goodnessOfFit(node, node.signal(fleetOf(h)));
    if (!tmpl || g.ratio < tmpl.ratio) { tmpl = g; which = h.name; }
  }
  const limit_nuis = gofLimit(nuis.dof), limit_tmpl = tmpl ? gofLimit(tmpl.dof) : null;
  return { nuis, tmpl, which, n_cands: hs.length, limit_nuis, limit_tmpl, fail: tmpl ? tmpl.ratio > limit_tmpl : nuis.ratio > limit_nuis };
}

export function goodnessOfFit(node, S = null) {
  const rows = [];
  for (let r = 0; r < node.nRows; r++) if (r < node.nPseudo || node.hasData[r]) rows.push(r);
  const p0 = node.p, p = p0 + (S ? 1 : 0), n = rows.length;
  const A = new Float64Array(n * p), y = new Float64Array(n), w = new Float64Array(n);
  rows.forEach((r, i) => {
    for (let c = 0; c < p0; c++) A[i * p + c] = node.A[r * p0 + c];
    if (S) A[i * p + p0] = S[r];
    y[i] = node.y[r];
    w[i] = 1 / (node.sigma[r] * node.sigma[r]);
  });
  let q = 0;
  for (let c = 0; c < p; c++) { for (let i = 0; i < n; i++) if (A[i * p + c] !== 0) { q++; break; } }
  const res = wlsResidual(A, n, p, y, w);
  let chi2 = 0;
  for (let i = 0; i < n; i++) chi2 += w[i] * res[i] * res[i];
  const dof = n - q;
  return { chi2, dof, ratio: dof > 0 ? chi2 / dof : NaN, n, params: q };
}

// 這個比值在「誤差欄正確」時的 99% 上界（χ²_dof ÷ dof 的 Wilson–Hilferty 近似）；超過就判「殘差配不上誤差欄」。
export function gofLimit(dof, z = 2.3263478740408408) {
  const a = 2 / (9 * dof);
  return (1 - a + z * Math.sqrt(a)) ** 3;
}
