// 克卜勒參考軌道與物理常數：逐行照基底 perturber_forward_model.py（KeplerOrbit.from_jpl、state、_gravity_gradient、PerturberFleet）。
import { pyMod } from "./numeric.js";

export const GM_SUN = 4.0 * Math.PI ** 2;            // AU^3 / yr^2
export const EARTH_MASS_SUN = 3.0034896149e-6;
export const AU_KM = 1.495978707e8;
export const AU_M = AU_KM * 1000.0;
const D2R = Math.PI / 180;

// JPL 近似克卜勒根數（1800–2050，J2000 黃道）：a, e, I, L, 近日點經度, 升交點經度
export const ELEMENTS = {
  Earth: [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0],
  Mars: [1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891],
  Jupiter: [5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909],
  Saturn: [9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448],
  Pluto: [39.48211675, 0.24882730, 17.14001206, 238.92903833, 224.06891629, 110.30393684],
};

export class KeplerOrbit {
  constructor(a, e, inc, node, argp, m0, gm = GM_SUN) {
    Object.assign(this, { a, e, inc, node, argp, m0, gm });
    this.n = Math.sqrt(gm / a ** 3);
    const co = Math.cos(node), so = Math.sin(node), cw = Math.cos(argp), sw = Math.sin(argp);
    const ci = Math.cos(inc), si = Math.sin(inc);
    this.R = [co * cw - so * sw * ci, -co * sw - so * cw * ci,
      so * cw + co * sw * ci, -so * sw + co * cw * ci,
      sw * si, cw * si];
    this.fac = Math.sqrt(1 - e ** 2);
    this.sqgma = Math.sqrt(gm * a);
  }

  static fromJpl(name) {
    const [a, e, inc, L, varpi, node] = ELEMENTS[name];
    return new KeplerOrbit(a, e, inc * D2R, node * D2R, (varpi - node) * D2R, (L - varpi) * D2R);
  }

  get meanMotion() { return this.n; }

  // 日心黃道 [x, y, z, vx, vy, vz]，t＝J2000 起的年
  state(t, out = new Float64Array(6)) {
    let M = this.m0 + this.n * t;
    M = pyMod(M + Math.PI, 2 * Math.PI) - Math.PI;
    const e = this.e;
    let E = e < 0.8 ? M : Math.PI;
    for (let k = 0; k < 50; k++) {
      const dE = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
      E -= dE;
      if (Math.abs(dE) < 1e-15) break;
    }
    const cE = Math.cos(E), sE = Math.sin(E);
    const xo = this.a * (cE - e), yo = this.a * this.fac * sE;
    const r = this.a * (1 - e * cE);
    const vxo = -this.sqgma / r * sE, vyo = this.sqgma / r * this.fac * cE;
    const R = this.R;
    out[0] = R[0] * xo + R[1] * yo; out[1] = R[2] * xo + R[3] * yo; out[2] = R[4] * xo + R[5] * yo;
    out[3] = R[0] * vxo + R[1] * vyo; out[4] = R[2] * vxo + R[3] * vyo; out[5] = R[4] * vxo + R[5] * vyo;
    return out;
  }
}

const ORBITS = {};
export function orbitOf(name) {
  return ORBITS[name] || (ORBITS[name] = KeplerOrbit.fromJpl(name));
}

// 重力梯度 G(r) = −GM (I/|r|³ − 3 r rᵀ/|r|⁵)，寫進 out[9]（列優先）
export function gravityGradient(x, y, z, out) {
  const rn = Math.sqrt(x * x + y * y + z * z);
  const r3 = rn ** 3, r5 = rn ** 5;
  const r = [x, y, z];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
    out[3 * i + j] = -GM_SUN * ((i === j ? 1 : 0) / r3 - 3.0 * r[i] * r[j] / r5);
  }
  return out;
}

// 單體艦隊（PerturberFleet，N=1）：圓軌道半徑 R、傾角、升交點、參考時刻的緯度幅角
export class Fleet {
  constructor({ mass = 1.0, radius, inc, node, u, epoch = 2026.0 }) {
    Object.assign(this, { mass, radius, inc, node, u, epoch });
    this.n = Math.sqrt(GM_SUN / radius ** 3);
    this.gm = GM_SUN * mass * EARTH_MASS_SUN;
    const O = node * D2R, i = inc * D2R;
    this.cO = Math.cos(O); this.sO = Math.sin(O); this.ci = Math.cos(i); this.si = Math.sin(i);
    this.u0 = u * D2R;
  }

  // 位置 [3]（t＝J2000 起的年）：公式逐字同基底 positions
  position(t, out) {
    const uu = this.u0 + this.n * (t - (this.epoch - 2000.0));
    const cu = Math.cos(uu), su = Math.sin(uu);
    out[0] = this.radius * (this.cO * cu - this.sO * su * this.ci);
    out[1] = this.radius * (this.sO * cu + this.cO * su * this.ci);
    out[2] = this.radius * (su * this.si);
    return out;
  }
}
