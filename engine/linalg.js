// 小型稠密線性代數（列優先 Float64Array）。對應原模型用到的 np.linalg.inv、solve、qr、eigvalsh、lstsq。

// n×n 反矩陣（高斯–約當、部分選主元）
export function inv(A, n) {
  const M = new Float64Array(A);
  const X = new Float64Array(n * n);
  for (let i = 0; i < n; i++) X[i * n + i] = 1;
  for (let c = 0; c < n; c++) {
    let p = c, best = Math.abs(M[c * n + c]);
    for (let r = c + 1; r < n; r++) { const v = Math.abs(M[r * n + c]); if (v > best) { best = v; p = r; } }
    if (p !== c) {
      for (let k = 0; k < n; k++) {
        let t = M[c * n + k]; M[c * n + k] = M[p * n + k]; M[p * n + k] = t;
        t = X[c * n + k]; X[c * n + k] = X[p * n + k]; X[p * n + k] = t;
      }
    }
    const d = M[c * n + c];
    for (let k = 0; k < n; k++) { M[c * n + k] /= d; X[c * n + k] /= d; }
    for (let r = 0; r < n; r++) {
      if (r === c) continue;
      const f = M[r * n + c];
      if (f === 0) continue;
      for (let k = 0; k < n; k++) { M[r * n + k] -= f * M[c * n + k]; X[r * n + k] -= f * X[c * n + k]; }
    }
  }
  return X;
}

// 解 N X = B（N：p×p，B：p×k，列優先），LU 部分選主元
export function solve(N, p, B, k) {
  const L = new Float64Array(N);
  const X = new Float64Array(B);
  for (let c = 0; c < p; c++) {
    let piv = c, best = Math.abs(L[c * p + c]);
    for (let r = c + 1; r < p; r++) { const v = Math.abs(L[r * p + c]); if (v > best) { best = v; piv = r; } }
    if (piv !== c) {
      for (let j = 0; j < p; j++) { const t = L[c * p + j]; L[c * p + j] = L[piv * p + j]; L[piv * p + j] = t; }
      for (let j = 0; j < k; j++) { const t = X[c * k + j]; X[c * k + j] = X[piv * k + j]; X[piv * k + j] = t; }
    }
    const d = L[c * p + c];
    for (let r = c + 1; r < p; r++) {
      const f = L[r * p + c] / d;
      if (f === 0) continue;
      L[r * p + c] = f;
      for (let j = c + 1; j < p; j++) L[r * p + j] -= f * L[c * p + j];
      for (let j = 0; j < k; j++) X[r * k + j] -= f * X[c * k + j];
    }
  }
  for (let c = p - 1; c >= 0; c--) {
    const d = L[c * p + c];
    for (let j = 0; j < k; j++) {
      let s = X[c * k + j];
      for (let m = c + 1; m < p; m++) s -= L[c * p + m] * X[m * k + j];
      X[c * k + j] = s / d;
    }
  }
  return X;
}

// 薄 QR 的 Q（n×p，Householder）。符號慣例和 LAPACK 可能不同，但因果濾波器只用到每個前綴的欄空間，結果不變。
export function qrQ(A, n, p) {
  const R = new Float64Array(A);
  const vs = [];
  for (let c = 0; c < p; c++) {
    let norm = 0;
    for (let r = c; r < n; r++) norm += R[r * p + c] ** 2;
    norm = Math.sqrt(norm);
    const v = new Float64Array(n - c);
    const a0 = R[c * p + c];
    const alpha = a0 >= 0 ? -norm : norm;
    for (let r = c; r < n; r++) v[r - c] = R[r * p + c];
    v[0] -= alpha;
    let vn = 0;
    for (let i = 0; i < v.length; i++) vn += v[i] * v[i];
    vn = Math.sqrt(vn);
    if (vn > 0) for (let i = 0; i < v.length; i++) v[i] /= vn;
    vs.push(v);
    for (let j = c; j < p; j++) {
      let s = 0;
      for (let r = c; r < n; r++) s += v[r - c] * R[r * p + j];
      s *= 2;
      for (let r = c; r < n; r++) R[r * p + j] -= s * v[r - c];
    }
  }
  // Q = H_0 H_1 … H_{p−1} [I_p; 0]
  const Q = new Float64Array(n * p);
  for (let i = 0; i < p; i++) Q[i * p + i] = 1;
  for (let c = p - 1; c >= 0; c--) {
    const v = vs[c];
    for (let j = 0; j < p; j++) {
      let s = 0;
      for (let r = c; r < n; r++) s += v[r - c] * Q[r * p + j];
      s *= 2;
      for (let r = c; r < n; r++) Q[r * p + j] -= s * v[r - c];
    }
  }
  return Q;
}

// 對稱矩陣的最小特徵值（循環 Jacobi）
export function symMinEig(N, p) {
  const A = new Float64Array(N);
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0, diag = 0;
    for (let i = 0; i < p; i++) {
      diag += A[i * p + i] ** 2;
      for (let j = i + 1; j < p; j++) off += A[i * p + j] ** 2;
    }
    if (off <= 1e-34 * diag || off === 0) break;
    for (let i = 0; i < p - 1; i++) for (let j = i + 1; j < p; j++) {
      const aij = A[i * p + j];
      if (aij === 0) continue;
      const aii = A[i * p + i], ajj = A[j * p + j];
      const theta = (ajj - aii) / (2 * aij);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < p; k++) {
        const aki = A[k * p + i], akj = A[k * p + j];
        A[k * p + i] = c * aki - s * akj;
        A[k * p + j] = s * aki + c * akj;
      }
      for (let k = 0; k < p; k++) {
        const aik = A[i * p + k], ajk = A[j * p + k];
        A[i * p + k] = c * aik - s * ajk;
        A[j * p + k] = s * aik + c * ajk;
      }
    }
  }
  let m = Infinity;
  for (let i = 0; i < p; i++) m = Math.min(m, A[i * p + i]);
  return m;
}

// 最小平方的殘差投影器：P(b) = b − A·argmin‖A x − b‖（A：m×p，欄滿秩）。預先做一次 QR，之後每個 b 只要 O(m p)。
export function residualProjector(A, m, p) {
  const Q = qrQ(A, m, p);
  return function project(b) {
    const out = new Float64Array(b);
    for (let j = 0; j < p; j++) {
      let s = 0;
      for (let i = 0; i < m; i++) s += Q[i * p + j] * b[i];
      for (let i = 0; i < m; i++) out[i] -= s * Q[i * p + j];
    }
    return out;
  };
}
