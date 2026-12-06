// 幾何：原模型的目錄（geo_model.Geometry、grid）與連續幾何（geo_cont.ContGeometry），外加 App 用的等面積天球格（HEALPix ring）。
import { pyMod } from "./numeric.js";
import { Fleet, GM_SUN } from "./kepler.js";

const D2R = Math.PI / 180, R2D = 180 / Math.PI;
export const RADIUS_AU = 50.0;
export const EPOCH = 2026.0;
export const LAMBDAS = Array.from({ length: 12 }, (_, i) => 30 * i);
export const HEMIS = ["S", "N"];
export const INCS = [8.0, 35.0, 80.0];

// 原模型的 72 個目錄幾何（順序同 geo_model.grid：傾角 → 半球 → 黃經）
export function catalog() {
  const out = [];
  for (const inc of INCS) for (const hemi of HEMIS) for (const lam of LAMBDAS) {
    const u = hemi === "S" ? 270.0 : 90.0;
    const node = hemi === "S" ? pyMod(lam + 90.0, 360.0) : pyMod(lam - 90.0, 360.0);
    const name = `L${String(pyMod(Math.round(lam), 360)).padStart(3, "0")}${hemi}i${String(Math.trunc(inc)).padStart(2, "0")}`;
    out.push({ name, lam, hemi, incCat: inc, inc, node, u, beta: hemi === "S" ? -inc : inc, psi: 0.0 });
  }
  return out;
}

function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
function dot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// 連續幾何（λ、β 是參考時刻的日心黃道經緯度，ψ 是運動方向：從正東往北量，|ψ| < 90° 為順行）→ (i, Ω, u) 度。照 ContGeometry.elements。
export function elements(lamDeg, betaDeg, psiDeg) {
  const lam = lamDeg * D2R, beta = betaDeg * D2R, psi = psiDeg * D2R;
  const p = [Math.cos(beta) * Math.cos(lam), Math.cos(beta) * Math.sin(lam), Math.sin(beta)];
  const east = [-Math.sin(lam), Math.cos(lam), 0.0];
  const north = [-Math.sin(beta) * Math.cos(lam), -Math.sin(beta) * Math.sin(lam), Math.cos(beta)];
  const v = [0, 1, 2].map((k) => Math.cos(psi) * east[k] + Math.sin(psi) * north[k]);
  let h = cross(p, v);
  const hn = Math.hypot(h[0], h[1], h[2]);
  h = h.map((x) => x / hn);
  const inc = Math.acos(Math.max(-1.0, Math.min(1.0, h[2]))) * R2D;
  const si = Math.sqrt(Math.max(0.0, 1.0 - h[2] ** 2));
  let node, u;
  if (si < 1e-12) {
    node = 0.0;
    u = Math.atan2(p[1], p[0]) * R2D;
  } else {
    node = Math.atan2(h[0], -h[1]) * R2D;
    const N = [Math.cos(node * D2R), Math.sin(node * D2R), 0.0];
    const Wv = cross(h, N);
    u = Math.atan2(dot(p, Wv), dot(p, N)) * R2D;
  }
  return { inc, node: pyMod(node, 360.0), u: pyMod(u, 360.0) };
}

export function fleetOf({ lam, beta, psi, radius = RADIUS_AU, epoch = EPOCH, mass = 1.0 }) {
  const { inc, node, u } = elements(lam, beta, psi);
  return new Fleet({ mass, radius, inc, node, u, epoch });
}

// 參考時刻的位置與速度方向（單位向量），照 ContGeometry.pv
export function pv({ lam, beta, psi, radius = RADIUS_AU, epoch = EPOCH }, atEpoch) {
  const { inc, node, u: u0 } = elements(lam, beta, psi);
  const n = Math.sqrt(GM_SUN / radius ** 3);
  const u = u0 * D2R + n * (atEpoch - epoch);
  const O = node * D2R, i = inc * D2R;
  const p = [Math.cos(O) * Math.cos(u) - Math.sin(O) * Math.sin(u) * Math.cos(i),
    Math.sin(O) * Math.cos(u) + Math.cos(O) * Math.sin(u) * Math.cos(i), Math.sin(u) * Math.sin(i)];
  const v = [-Math.cos(O) * Math.sin(u) - Math.sin(O) * Math.cos(u) * Math.cos(i),
    -Math.sin(O) * Math.sin(u) + Math.cos(O) * Math.cos(u) * Math.cos(i), Math.cos(u) * Math.sin(i)];
  return { p, v };
}

export function fromPv(p, v, epoch, radius = RADIUS_AU) {
  const lam = Math.atan2(p[1], p[0]);
  const beta = Math.asin(Math.max(-1.0, Math.min(1.0, p[2])));
  const east = [-Math.sin(lam), Math.cos(lam), 0.0];
  const north = [-Math.sin(beta) * Math.cos(lam), -Math.sin(beta) * Math.sin(lam), Math.cos(beta)];
  const psi = Math.atan2(dot(v, north), dot(v, east));
  return { lam: pyMod(lam * R2D, 360.0), beta: beta * R2D, psi: psi * R2D, radius, epoch };
}

// 兩個結構雙胞胎：黃道鏡像（z → −z）與對蹠（同一條軌道的對面），照 ContGeometry.twins
export function twins(g, epoch = EPOCH) {
  const { p, v } = pv(g, epoch);
  const flip = (x) => [x[0], x[1], -x[2]];
  return { mirror: fromPv(flip(p), flip(v), epoch, g.radius), antipode: fromPv(p.map((x) => -x), v.map((x) => -x), epoch, g.radius) };
}

export function angleDeg(lam1, beta1, lam2, beta2) {
  const a = [Math.cos(beta1 * D2R) * Math.cos(lam1 * D2R), Math.cos(beta1 * D2R) * Math.sin(lam1 * D2R), Math.sin(beta1 * D2R)];
  const b = [Math.cos(beta2 * D2R) * Math.cos(lam2 * D2R), Math.cos(beta2 * D2R) * Math.sin(lam2 * D2R), Math.sin(beta2 * D2R)];
  return Math.acos(Math.max(-1, Math.min(1, dot(a, b)))) * R2D;
}

// ── HEALPix ring 方案（等面積天球格；這裡的 θ、φ 是黃道座標：β = 90° − θ、λ = φ） ──
export function npix(nside) { return 12 * nside * nside; }

export function pix2ang(nside, pix) {
  const np = 12 * nside * nside, ncap = 2 * nside * (nside - 1);
  const fact2 = 4 / np, fact1 = 2 * nside * fact2;
  let z, phi;
  if (pix < ncap) {
    const iring = (1 + Math.floor(Math.sqrt(1 + 2 * pix))) >> 1;
    const iphi = pix + 1 - 2 * iring * (iring - 1);
    z = 1 - iring * iring * fact2;
    phi = (iphi - 0.5) * Math.PI / (2 * iring);
  } else if (pix < np - ncap) {
    const ip = pix - ncap;
    const iring = Math.floor(ip / (4 * nside)) + nside;
    const iphi = (ip % (4 * nside)) + 1;
    const fodd = ((iring + nside) & 1) ? 1 : 0.5;
    z = (2 * nside - iring) * fact1;
    phi = (iphi - fodd) * Math.PI / (2 * nside);
  } else {
    const ip = np - pix;
    const iring = (1 + Math.floor(Math.sqrt(2 * ip - 1))) >> 1;
    const iphi = 4 * iring + 1 - (ip - 2 * iring * (iring - 1));
    z = -1 + iring * iring * fact2;
    phi = (iphi - 0.5) * Math.PI / (2 * iring);
  }
  return { lam: phi * R2D, beta: Math.asin(Math.max(-1, Math.min(1, z))) * R2D };
}

export function ang2pix(nside, lamDeg, betaDeg) {
  const z = Math.sin(betaDeg * D2R), za = Math.abs(z);
  const tt = pyMod(lamDeg * D2R, 2 * Math.PI) * (2 / Math.PI);
  const np = 12 * nside * nside, ncap = 2 * nside * (nside - 1);
  if (za <= 2 / 3) {
    const t1 = nside * (0.5 + tt), t2 = nside * z * 0.75;
    const jp = Math.floor(t1 - t2), jm = Math.floor(t1 + t2);
    const ir = nside + 1 + jp - jm;
    const kshift = 1 - (ir & 1);
    let ip = Math.floor((jp + jm - nside + kshift + 1) / 2);
    ip = pyMod(ip, 4 * nside);
    return ncap + (ir - 1) * 4 * nside + ip;
  }
  const tp = tt - Math.floor(tt);
  const tmp = nside * Math.sqrt(3 * (1 - za));
  const jp = Math.floor(tp * tmp), jm = Math.floor((1 - tp) * tmp);
  const ir = jp + jm + 1;
  let ip = Math.floor(tt * ir);
  ip = pyMod(ip, 4 * ir);
  return z > 0 ? 2 * ir * (ir - 1) + ip : np - 2 * ir * (ir + 1) + ip;
}
