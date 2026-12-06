// 數值小工具：照 NumPy／Python 的寫法重現時間格與取整，讓 JS 和原模型用同一組時刻。
// 原模型：天文推論去中心化 core/forward_fast.py（_times_key、_fine_stm_cached）、geo_model.node_epochs（np.arange）。

// Python 的 a % b（結果和除數同號）
export function pyMod(a, b) {
  let m = a % b;
  if (m !== 0 && (b < 0) !== (m < 0)) m += b;
  return m;
}

// Python round(x, 12)：toFixed 用精確的十進位展開（只有剛好一半時規則不同，這裡的時刻不會碰到）
export function round12(x) {
  return parseFloat(x.toFixed(12));
}

// np.arange(start, stop, step) 的浮點值：第 i 個＝start + i*delta，delta＝(start+step)−start（NumPy 的 DOUBLE_fill）
export function arangeNumpy(start, step, n) {
  const out = new Float64Array(n);
  if (n === 0) return out;
  out[0] = start;
  if (n === 1) return out;
  out[1] = start + step;
  const delta = out[1] - start;
  for (let i = 2; i < n; i++) out[i] = start + i * delta;
  return out;
}

export function arangeLen(start, stop, step) {
  return Math.max(0, Math.ceil((stop - start) / step));
}

// np.linspace(a, b, n)：y_i = i*step + a，最後一個設成 b
export function linspace(a, b, n) {
  const out = new Float64Array(n);
  if (n === 1) { out[0] = a; return out; }
  const step = (b - a) / (n - 1);
  for (let i = 0; i < n; i++) out[i] = i * step + a;
  out[n - 1] = b;
  return out;
}

// forward_fast._times_key 之後的粗格：linspace(round12(t0), round12(t1), n)
export function coarseFromTimes(times) {
  const n = times.length;
  return linspace(round12(times[0]), round12(times[n - 1]), n);
}

// forward_fast._fine_stm_cached 的細格：每段 linspace(c_i, c_{i+1}, sub+1)[:-1]，最後補 c_{n-1}
export function fineGrid(coarse, sub) {
  const n = coarse.length;
  const out = new Float64Array((n - 1) * sub + 1);
  let k = 0;
  for (let i = 0; i < n - 1; i++) {
    const seg = linspace(coarse[i], coarse[i + 1], sub + 1);
    for (let j = 0; j < sub; j++) out[k++] = seg[j];
  }
  out[k] = coarse[n - 1];
  return out;
}

export function logsumexp(arr) {
  let m = -Infinity;
  for (const v of arr) if (v > m) m = v;
  if (m === -Infinity) return -Infinity;
  let s = 0;
  for (const v of arr) s += Math.exp(v - m);
  return m + Math.log(s);
}

export function relDiff(a, b) {
  let num = 0, den = 0;
  for (let i = 0; i < a.length; i++) { const d = a[i] - b[i]; num += d * d; den += b[i] * b[i]; }
  return den === 0 ? Math.sqrt(num) : Math.sqrt(num / den);
}
