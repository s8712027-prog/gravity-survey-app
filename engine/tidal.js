// 物理強化 2（04_物理強化.md）：黃道上的排除距離（照潮汐比例換算），對照 Fienga et al. 2020（A&A 640, A6）。
//   天空圖每個方向取最鬆的上限（survey.js 的 summarize().loose）；黃道那一圈＝|β| 最小的那一圈（HEALPix 的赤道環，黃緯 0°）。
//   E(R)＝那一圈最鬆的上限；P9 這麼遠時弧段內幾乎不動，上限 ∝ 距離³（潮汐），所以 Y_M ＝ R·(M/E)^(1/3)：
//   距離小於 Y_M 時，黃道上每個方向都排除質量 M。
//   Fienga 2020 表 3（INPOP19a 全部資料、每個位置整個重擬合；兩個準則的轉折都落在格點之間）：
//   5 地球質量在 500–600 AU 之間開始有可接受的區域，10 地球質量在 650–700 AU 之間。
export const FIENGA2020 = {
  cite: "A. Fienga, A. Di Ruscio, L. Bernus, P. Deram, D. Durante, J. Laskar, L. Iess, A&A 640, A6 (2020)",
  doi: "10.1051/0004-6361/202037919",
  bracket: { 5: [500, 600], 10: [650, 700] },
  dchi2: 920,   // T2 的排除門檻：Φ⁻¹(0.997)·√(2ñ)，ñ ＝ 56,006 筆敏感資料（表 1）→ 919.7（tools/compare_fienga2020.mjs 算）
};
export const TIDAL_MIN_R = 400;   // 小於這個距離不給（弧段內會動，潮汐比例不準；Fienga 從 400 AU 起算）

// rows：mapChunk 的結果；loose：summarize(rows, R).loose。回傳 null（這個距離不給）或
//   { R, n, lam, E, Y: {5, 10} }；黃道上有方向沒有資訊 → { R, n, unbounded: true }；有偵測、黃道上全部排除 → { R, n, allExcluded: true }
export function eclipticExclusion(rows, loose, R, masses = [5, 10]) {
  if (!(R >= TIDAL_MIN_R)) return null;
  let bmin = Infinity;
  for (const r of rows) bmin = Math.min(bmin, Math.abs(r.beta));
  let iMax = -1, n = 0, unbounded = false;
  rows.forEach((r, i) => {
    if (Math.abs(r.beta) > bmin + 1e-9) return;
    n += 1;
    const m = loose[i];
    if (m === null) return;
    if (!Number.isFinite(m)) { unbounded = true; return; }
    if (iMax < 0 || m > loose[iMax]) iMax = i;
  });
  if (unbounded) return { R, n, unbounded: true };
  if (iMax < 0) return { R, n, allExcluded: true };
  const E = loose[iMax];
  const Y = {};
  for (const M of masses) Y[M] = R * Math.cbrt(M / E);
  return { R, n, lam: rows[iMax].lam, E, Y };
}
