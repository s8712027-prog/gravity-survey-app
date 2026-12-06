// 今晚在天上的位置：黃道座標（J2000）→ 赤道 → 使用者所在地的地平座標；太陽用低精度公式（誤差約 0.01°，判斷天黑夠用）。
// 歲差（2000 → 現在約 0.4°）不改：讀出的可信圓半徑是幾度到幾十度，這個差看不出來。
const D2R = Math.PI / 180, R2D = 180 / Math.PI;
const EPS = 23.4392911 * D2R;

export function jdOfDate(d) { return d.getTime() / 86400000 + 2440587.5; }

export function eclToEq(lamDeg, betaDeg) {
  const l = lamDeg * D2R, b = betaDeg * D2R;
  const x = Math.cos(b) * Math.cos(l), y = Math.cos(b) * Math.sin(l), z = Math.sin(b);
  const ye = y * Math.cos(EPS) - z * Math.sin(EPS), ze = y * Math.sin(EPS) + z * Math.cos(EPS);
  return { ra: ((Math.atan2(ye, x) * R2D) % 360 + 360) % 360, dec: Math.asin(Math.max(-1, Math.min(1, ze))) * R2D };
}

export function gmstDeg(jd) { return ((280.46061837 + 360.98564736629 * (jd - 2451545.0)) % 360 + 360) % 360; }

export function altAz(raDeg, decDeg, latDeg, lonDeg, jd) {
  const H = (gmstDeg(jd) + lonDeg - raDeg) * D2R, d = decDeg * D2R, f = latDeg * D2R;
  const sa = Math.sin(d) * Math.sin(f) + Math.cos(d) * Math.cos(f) * Math.cos(H);
  const alt = Math.asin(Math.max(-1, Math.min(1, sa)));
  const az = Math.atan2(-Math.cos(d) * Math.sin(H), Math.sin(d) * Math.cos(f) - Math.cos(d) * Math.sin(f) * Math.cos(H));
  return { alt: alt * R2D, az: ((az * R2D) % 360 + 360) % 360 };
}

export function sunEq(jd) {
  const n = jd - 2451545.0;
  const L = 280.460 + 0.9856474 * n, g = (357.528 + 0.9856003 * n) * D2R;
  const lam = L + 1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g);
  return eclToEq(lam, 0);
}

// 從 jd0 起 hours 小時、每 stepMin 分鐘：每個目標在天黑（太陽 < −12°）時的最高仰角與時刻、仰角 > 30° 的時數
export function nightPlan(targets, latDeg, lonDeg, jd0, hours = 24, stepMin = 10) {
  const steps = Math.round(hours * 60 / stepMin);
  const eq = targets.map((t) => eclToEq(t.lam, t.beta));
  const out = targets.map((t) => ({ ...t, bestAlt: -90, bestJd: null, bestAz: null, hoursAbove30: 0 }));
  let darkSteps = 0;
  for (let i = 0; i <= steps; i++) {
    const jd = jd0 + i * stepMin / 1440;
    const s = sunEq(jd);
    if (altAz(s.ra, s.dec, latDeg, lonDeg, jd).alt >= -12) continue;
    darkSteps++;
    eq.forEach((e, k) => {
      const p = altAz(e.ra, e.dec, latDeg, lonDeg, jd);
      if (p.alt > out[k].bestAlt) { out[k].bestAlt = p.alt; out[k].bestJd = jd; out[k].bestAz = p.az; }
      if (p.alt > 30) out[k].hoursAbove30 += stepMin / 60;
    });
  }
  return { targets: out, darkHours: darkSteps * stepMin / 60, eq };
}
