// 特殊函數：erfc、erfcx、log_ndtr（對應 scipy.special；log_ndtr 的分段照 scipy 的 Faddeeva 寫法）。
// 小引數：erf 的正項級數 erf(x) = (2/√π) e^{−x²} Σ 2ⁿ x^{2n+1} / (2n+1)!!（全正項、不抵消）；
// 大引數（x ≥ CF_FROM）：erfcx 的連分數（修正 Lentz），直接得到 e^{x²} erfc(x)，不經過 1 − erf。
const SQRT_PI = Math.sqrt(Math.PI);
const CF_FROM = 1.5;

function erfSeries(x) {          // x ≥ 0、x < CF_FROM
  const x2 = x * x;
  let term = x, sum = x;
  for (let n = 1; n < 500; n++) {
    term *= 2 * x2 / (2 * n + 1);
    sum += term;
    if (term < 1e-17 * sum) break;
  }
  return (2 / SQRT_PI) * Math.exp(-x2) * sum;
}

function erfcxCF(x) {            // x ≥ CF_FROM：erfcx(x) = 1 / (√π · (x + (1/2)/(x + 1/(x + (3/2)/(x + …)))))
  const tiny = 1e-300;
  let f = x, C = x, D = 0;
  for (let j = 1; j < 5000; j++) {
    const a = 0.5 * j;
    D = x + a * D; if (D === 0) D = tiny; D = 1 / D;
    C = x + a / C; if (C === 0) C = tiny;
    const delta = C * D;
    f *= delta;
    if (Math.abs(delta - 1) < 1e-16) break;
  }
  return 1 / (SQRT_PI * f);
}

export function erfcx(x) {
  if (x >= CF_FROM) return erfcxCF(x);
  if (x >= 0) return Math.exp(x * x) * (1 - erfSeries(x));
  // 負引數：erfcx(x) = 2 e^{x²} − erfcx(−x)
  const ex = Math.exp(x * x);
  return 2 * ex - erfcx(-x);
}

export function erfc(x) {
  if (x >= CF_FROM) return Math.exp(-x * x) * erfcxCF(x);
  if (x >= 0) return 1 - erfSeries(x);
  return 2 - erfc(-x);
}

// log Φ(a)，Φ＝標準常態分布函數。scipy：t = a·(1/√2)；a < −1 用 log(erfcx(−t)/2) − t²，否則 log1p(−erfc(t)/2)
export function logNdtr(a) {
  const t = a * Math.SQRT1_2;            // scipy：x*NPY_SQRT1_2（大引數時 t 的捨入會被 e^{−t²} 放大，寫法要一樣）
  if (a < -1.0) return Math.log(erfcx(-t) / 2) - t * t;
  return Math.log1p(-erfc(t) / 2);
}
