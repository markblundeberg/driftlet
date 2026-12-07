// Eigensystem of a small dense upper Hessenberg projection, leaving its input intact.
// Returns the converged Ritz values and right vectors, and whether the QR sweep finished.
// The real double-shift and complex single-shift kernels are carried over from 1.x's src/stability.js.
const EPS = Number.EPSILON;
function cdiv(a, b, c, d) {
  if (Math.abs(c) >= Math.abs(d)) {
    const r = d / c, den = c + d * r;
    return [(a + b * r) / den, (b - a * r) / den];
  }
  const r = c / d, den = c * r + d;
  return [(a * r + b) / den, (b * r - a) / den];
}

// --- Small dense real upper-Hessenberg Francis double-shift QR eigensolver (m ≤ 40) ---

export function realHessenbergEig(Hin, m) {
  const H = Array.from({ length: m }, (_, i) => Float64Array.from(Hin[i].subarray(0, m)));
  const Q = Array.from({ length: m }, (_, i) => {
    const row = new Float64Array(m);
    row[i] = 1;
    return row;
  });
  let normH = 0;
  for (let i = 0; i < m; i++) for (let j = Math.max(0, i - 1); j < m; j++) normH += Math.abs(H[i][j]);

  let nn = m - 1, iter = 0, totalIter = 0;
  const maxTotal = 60 * m;
  while (nn >= 0 && totalIter < maxTotal) {
    let l = nn;
    while (l > 0) {
      const s = Math.abs(H[l - 1][l - 1]) + Math.abs(H[l][l]);
      const tol = EPS * (s > 0 ? s : normH || 1);
      if (Math.abs(H[l][l - 1]) <= tol) { H[l][l - 1] = 0; break; }
      l--;
    }
    if (l === nn) {
      nn--;
      iter = 0;
      continue;
    }
    if (l === nn - 1) {
      const a = H[l][l], b = H[l][nn], c = H[nn][l], d = H[nn][nn];
      const df = 0.5 * (a - d), disc = df * df + b * c;
      if (disc >= 0) {
        const z = df >= 0 ? Math.sqrt(disc) : -Math.sqrt(disc);
        const p = df + z;
        let cs, sn;
        if (Math.abs(p) + Math.abs(c) >= Math.abs(b) + Math.abs(p)) {
          const r = Math.hypot(p, c);
          cs = r > 0 ? p / r : 1;
          sn = r > 0 ? c / r : 0;
        } else {
          const r = Math.hypot(b, p);
          cs = r > 0 ? b / r : 1;
          sn = r > 0 ? -p / r : 0;
        }
        for (let j = l; j < m; j++) {
          const t1 = H[l][j], t2 = H[nn][j];
          H[l][j] = cs * t1 + sn * t2;
          H[nn][j] = -sn * t1 + cs * t2;
        }
        for (let i = 0; i <= nn; i++) {
          const t1 = H[i][l], t2 = H[i][nn];
          H[i][l] = cs * t1 + sn * t2;
          H[i][nn] = -sn * t1 + cs * t2;
        }
        for (let i = 0; i < m; i++) {
          const t1 = Q[i][l], t2 = Q[i][nn];
          Q[i][l] = cs * t1 + sn * t2;
          Q[i][nn] = -sn * t1 + cs * t2;
        }
        H[nn][l] = 0;
      }
      nn -= 2;
      iter = 0;
      continue;
    }
    iter++;
    totalIter++;
    let s, t;
    if (iter % 10 === 0) {
      const w = Math.abs(H[nn][nn - 1]) + Math.abs(H[nn - 1][nn - 2]);
      s = 1.5 * w;
      t = 0.5625 * w * w;
    } else {
      const a = H[nn - 1][nn - 1], b = H[nn - 1][nn], c = H[nn][nn - 1], d = H[nn][nn];
      s = a + d;
      t = a * d - b * c;
    }
    let k0 = nn - 2;
    let x = 0, y = 0, z = 0;
    for (; k0 >= l; k0--) {
      const h00 = H[k0][k0], h11 = H[k0 + 1][k0 + 1], h10 = H[k0 + 1][k0], h01 = H[k0][k0 + 1];
      x = h00 * h00 - s * h00 + t + h01 * h10;
      y = h10 * (h00 + h11 - s);
      z = h10 * H[k0 + 2][k0 + 1];
      if (k0 === l) break;
      const lhs = Math.abs(H[k0][k0 - 1]) * (Math.abs(y) + Math.abs(z));
      const rhs = EPS * Math.abs(x) * (Math.abs(H[k0 - 1][k0 - 1]) + Math.abs(h00) + Math.abs(h11));
      if (lhs <= rhs) break;
    }
    for (let k = k0; k <= nn - 1; k++) {
      const notLast = k < nn - 1;
      if (k > k0) {
        x = H[k][k - 1];
        y = H[k + 1][k - 1];
        z = notLast ? H[k + 2][k - 1] : 0;
      }
      const sc = Math.abs(x) + Math.abs(y) + Math.abs(z);
      if (sc === 0) continue;
      x /= sc; y /= sc; z /= sc;
      let r = Math.sqrt(x * x + y * y + z * z);
      if (x < 0) r = -r;
      if (r === 0) continue;
      if (k > k0) H[k][k - 1] = -r * sc;
      else if (k0 > l) H[k][k - 1] = -H[k][k - 1];
      x += r;
      const p = x / r, q = y / r, u = z / r;
      const wy = y / x, wz = z / x;
      for (let j = k; j < m; j++) {
        let v = H[k][j] + wy * H[k + 1][j];
        if (notLast) {
          v += wz * H[k + 2][j];
          H[k + 2][j] -= v * u;
        }
        H[k + 1][j] -= v * q;
        H[k][j] -= v * p;
      }
      const iMax = Math.min(nn, k + 3);
      for (let i = 0; i <= iMax; i++) {
        let v = p * H[i][k] + q * H[i][k + 1];
        if (notLast) {
          v += u * H[i][k + 2];
          H[i][k + 2] -= v * wz;
        }
        H[i][k + 1] -= v * wy;
        H[i][k] -= v;
      }
      for (let i = 0; i < m; i++) {
        let v = p * Q[i][k] + q * Q[i][k + 1];
        if (notLast) {
          v += u * Q[i][k + 2];
          Q[i][k + 2] -= v * wz;
        }
        Q[i][k + 1] -= v * wy;
        Q[i][k] -= v;
      }
      if (k > k0) {
        H[k + 1][k - 1] = 0;
        if (notLast) H[k + 2][k - 1] = 0;
      }
    }
  }

  // Only extract converged blocks (indices > nn if the iteration cap was hit).
  const startIdx = nn >= 0 ? nn + 1 : 0;
  const eigs = [];
  for (let i = startIdx; i < m; ) {
    if (i + 1 < m && H[i + 1][i] !== 0) {
      const a = H[i][i], b = H[i][i + 1], c = H[i + 1][i], d = H[i + 1][i + 1];
      const re = 0.5 * (a + d), df = 0.5 * (a - d);
      const disc = -(df * df + b * c);
      const im = disc > 0 ? Math.sqrt(disc) : 0;
      const yr = new Float64Array(m), yi = new Float64Array(m);
      if (Math.abs(b) >= Math.abs(c)) {
        yr[i] = b; yi[i] = 0;
        yr[i + 1] = re - a; yi[i + 1] = im;
      } else {
        yr[i] = re - d; yi[i] = im;
        yr[i + 1] = c; yi[i + 1] = 0;
      }
      for (let r = i - 1; r >= 0; ) {
        if (r > 0 && H[r][r - 1] !== 0) {
          let rhs1r = 0, rhs1i = 0, rhs2r = 0, rhs2i = 0;
          for (let j = r + 1; j <= i + 1; j++) {
            rhs1r -= H[r - 1][j] * yr[j]; rhs1i -= H[r - 1][j] * yi[j];
            rhs2r -= H[r][j] * yr[j]; rhs2i -= H[r][j] * yi[j];
          }
          const a11r = H[r - 1][r - 1] - re, a11i = -im, a12 = H[r - 1][r];
          const a21 = H[r][r - 1], a22r = H[r][r] - re, a22i = -im;
          const detr = a11r * a22r - a11i * a22i - a12 * a21;
          const deti = a11r * a22i + a11i * a22r;
          const n1r = rhs1r * a22r - rhs1i * a22i - a12 * rhs2r;
          const n1i = rhs1r * a22i + rhs1i * a22r - a12 * rhs2i;
          const n2r = a11r * rhs2r - a11i * rhs2i - a21 * rhs1r;
          const n2i = a11r * rhs2i + a11i * rhs2r - a21 * rhs1i;
          const dm = Math.hypot(detr, deti);
          if (dm > 0) {
            [yr[r - 1], yi[r - 1]] = cdiv(n1r, n1i, detr, deti);
            [yr[r], yi[r]] = cdiv(n2r, n2i, detr, deti);
          }
          r -= 2;
        } else {
          let sr = 0, si = 0;
          for (let j = r + 1; j <= i + 1; j++) {
            sr -= H[r][j] * yr[j];
            si -= H[r][j] * yi[j];
          }
          const dr = H[r][r] - re, di = -im;
          if (Math.hypot(dr, di) > 0) [yr[r], yi[r]] = cdiv(sr, si, dr, di);
          r--;
        }
      }
      const zr = new Float64Array(m), zi = new Float64Array(m);
      let n2 = 0;
      for (let r = 0; r < m; r++) {
        let ar = 0, ai = 0;
        for (let j = 0; j <= i + 1; j++) { ar += Q[r][j] * yr[j]; ai += Q[r][j] * yi[j]; }
        zr[r] = ar; zi[r] = ai;
        n2 += ar * ar + ai * ai;
      }
      const inv = n2 > 0 ? 1 / Math.sqrt(n2) : 1;
      for (let r = 0; r < m; r++) { zr[r] *= inv; zi[r] *= inv; }
      eigs.push({ re, im, zr, zi });
      const zic = Float64Array.from(zi, (v) => -v);
      eigs.push({ re, im: -im, zr: Float64Array.from(zr), zi: zic });
      i += 2;
    } else {
      const re = H[i][i];
      const y = new Float64Array(m);
      y[i] = 1;
      for (let r = i - 1; r >= 0; ) {
        if (r > 0 && H[r][r - 1] !== 0) {
          let rhs1 = 0, rhs2 = 0;
          for (let j = r + 1; j <= i; j++) { rhs1 -= H[r - 1][j] * y[j]; rhs2 -= H[r][j] * y[j]; }
          const a11 = H[r - 1][r - 1] - re, a12 = H[r - 1][r], a21 = H[r][r - 1], a22 = H[r][r] - re;
          const det = a11 * a22 - a12 * a21;
          if (Math.abs(det) > 0) {
            y[r - 1] = (rhs1 * a22 - a12 * rhs2) / det;
            y[r] = (a11 * rhs2 - a21 * rhs1) / det;
          }
          r -= 2;
        } else {
          let s = 0;
          for (let j = r + 1; j <= i; j++) s -= H[r][j] * y[j];
          const d = H[r][r] - re;
          y[r] = Math.abs(d) > 0 ? s / d : 0;
          r--;
        }
      }
      const zr = new Float64Array(m), zi = new Float64Array(m);
      let n2 = 0;
      for (let r = 0; r < m; r++) {
        let a = 0;
        for (let j = 0; j <= i; j++) a += Q[r][j] * y[j];
        zr[r] = a;
        n2 += a * a;
      }
      const inv = n2 > 0 ? 1 / Math.sqrt(n2) : 1;
      for (let r = 0; r < m; r++) zr[r] *= inv;
      eigs.push({ re, im: 0, zr, zi });
      i++;
    }
  }
  return { eigs, converged: nn < 0 };
}

// --- Small dense complex upper-Hessenberg Wilkinson QR eigensolver (for complex shifts) ---

export function complexHessenbergEig(Hrin, Hiin, m) {
  const Hr = Array.from({ length: m }, (_, i) => Float64Array.from(Hrin[i].subarray(0, m)));
  const Hi = Array.from({ length: m }, (_, i) => Float64Array.from(Hiin[i].subarray(0, m)));
  const Qr = Array.from({ length: m }, (_, i) => { const r = new Float64Array(m); r[i] = 1; return r; });
  const Qi = Array.from({ length: m }, () => new Float64Array(m));
  let normH = 0;
  for (let i = 0; i < m; i++) for (let j = Math.max(0, i - 1); j < m; j++) normH += Math.hypot(Hr[i][j], Hi[i][j]);

  const cs = new Float64Array(m), snr = new Float64Array(m), sni = new Float64Array(m);
  let nn = m - 1, iter = 0, totalIter = 0;
  const maxTotal = 60 * m;
  while (nn >= 0 && totalIter < maxTotal) {
    let l = nn;
    while (l > 0) {
      const s = Math.hypot(Hr[l - 1][l - 1], Hi[l - 1][l - 1]) + Math.hypot(Hr[l][l], Hi[l][l]);
      if (Math.hypot(Hr[l][l - 1], Hi[l][l - 1]) <= EPS * (s > 0 ? s : normH || 1)) {
        Hr[l][l - 1] = 0; Hi[l][l - 1] = 0;
        break;
      }
      l--;
    }
    if (l === nn) { nn--; iter = 0; continue; }
    iter++;
    totalIter++;
    let sr, si;
    if (iter % 10 === 0) {
      const w = Math.hypot(Hr[nn][nn - 1], Hi[nn][nn - 1]);
      sr = Hr[nn][nn] + 0.75 * w;
      si = Hi[nn][nn] + 0.4375 * w;
    } else {
      const a00r = Hr[nn - 1][nn - 1], a00i = Hi[nn - 1][nn - 1];
      const a01r = Hr[nn - 1][nn], a01i = Hi[nn - 1][nn];
      const a10r = Hr[nn][nn - 1], a10i = Hi[nn][nn - 1];
      const a11r = Hr[nn][nn], a11i = Hi[nn][nn];
      const trr = 0.5 * (a00r + a11r), tri = 0.5 * (a00i + a11i);
      const dfr = 0.5 * (a00r - a11r), dfi = 0.5 * (a00i - a11i);
      const discr = dfr * dfr - dfi * dfi + (a01r * a10r - a01i * a10i);
      const disci = 2 * dfr * dfi + (a01r * a10i + a01i * a10r);
      const dm = Math.hypot(discr, disci);
      const sqr = Math.sqrt(0.5 * (dm + Math.abs(discr)));
      const sqi = sqr > 0 ? Math.abs(disci) / (2 * sqr) : 0;
      let rr, ri;
      if (discr >= 0) { rr = sqr; ri = disci >= 0 ? sqi : -sqi; }
      else { rr = sqi; ri = disci >= 0 ? sqr : -sqr; }
      const l1r = trr + rr, l1i = tri + ri, l2r = trr - rr, l2i = tri - ri;
      if (Math.hypot(l1r - a11r, l1i - a11i) <= Math.hypot(l2r - a11r, l2i - a11i)) { sr = l1r; si = l1i; }
      else { sr = l2r; si = l2i; }
    }
    for (let i = l; i <= nn; i++) { Hr[i][i] -= sr; Hi[i][i] -= si; }
    for (let k = l; k < nn; k++) {
      const ar = Hr[k][k], ai = Hi[k][k], br = Hr[k + 1][k], bi = Hi[k + 1][k];
      const am = Math.hypot(ar, ai), bm = Math.hypot(br, bi), r = Math.hypot(am, bm);
      if (r === 0) { cs[k - l] = 1; snr[k - l] = 0; sni[k - l] = 0; continue; }
      const c = am / r;
      let svr, svi;
      if (am > 0) {
        const er = ar / am, ei = ai / am;
        svr = (er * br + ei * bi) / r;
        svi = (ei * br - er * bi) / r;
      } else {
        svr = 1; svi = 0;
      }
      cs[k - l] = c; snr[k - l] = svr; sni[k - l] = svi;
      for (let j = k; j < m; j++) {
        const xr = Hr[k][j], xi = Hi[k][j], yr = Hr[k + 1][j], yi = Hi[k + 1][j];
        Hr[k][j] = c * xr + (svr * yr - svi * yi);
        Hi[k][j] = c * xi + (svr * yi + svi * yr);
        Hr[k + 1][j] = -(svr * xr + svi * xi) + c * yr;
        Hi[k + 1][j] = -(svr * xi - svi * xr) + c * yi;
      }
      Hr[k + 1][k] = 0; Hi[k + 1][k] = 0;
    }
    for (let k = l; k < nn; k++) {
      const c = cs[k - l], svr = snr[k - l], svi = sni[k - l];
      const iMax = Math.min(nn, k + 1);
      for (let i = 0; i <= iMax; i++) {
        const xr = Hr[i][k], xi = Hi[i][k], yr = Hr[i][k + 1], yi = Hi[i][k + 1];
        Hr[i][k] = c * xr + (svr * yr + svi * yi);
        Hi[i][k] = c * xi + (svr * yi - svi * yr);
        Hr[i][k + 1] = -(svr * xr - svi * xi) + c * yr;
        Hi[i][k + 1] = -(svr * xi + svi * xr) + c * yi;
      }
      for (let i = 0; i < m; i++) {
        const xr = Qr[i][k], xi = Qi[i][k], yr = Qr[i][k + 1], yi = Qi[i][k + 1];
        Qr[i][k] = c * xr + (svr * yr + svi * yi);
        Qi[i][k] = c * xi + (svr * yi - svi * yr);
        Qr[i][k + 1] = -(svr * xr - svi * xi) + c * yr;
        Qi[i][k + 1] = -(svr * xi + svi * xr) + c * yi;
      }
    }
    for (let i = l; i <= nn; i++) { Hr[i][i] += sr; Hi[i][i] += si; }
  }

  const startIdx = nn >= 0 ? nn + 1 : 0;
  const eigs = [];
  for (let i = startIdx; i < m; i++) {
    const re = Hr[i][i], im = Hi[i][i];
    const yr = new Float64Array(m), yi = new Float64Array(m);
    yr[i] = 1;
    for (let r = i - 1; r >= 0; r--) {
      let sr = 0, si = 0;
      for (let j = r + 1; j <= i; j++) {
        sr -= Hr[r][j] * yr[j] - Hi[r][j] * yi[j];
        si -= Hr[r][j] * yi[j] + Hi[r][j] * yr[j];
      }
      const dr = Hr[r][r] - re, di = Hi[r][r] - im;
      if (Math.hypot(dr, di) > 0) [yr[r], yi[r]] = cdiv(sr, si, dr, di);
    }
    const zr = new Float64Array(m), zi = new Float64Array(m);
    let n2 = 0;
    for (let r = 0; r < m; r++) {
      let ar = 0, ai = 0;
      for (let j = 0; j <= i; j++) {
        ar += Qr[r][j] * yr[j] - Qi[r][j] * yi[j];
        ai += Qr[r][j] * yi[j] + Qi[r][j] * yr[j];
      }
      zr[r] = ar; zi[r] = ai;
      n2 += ar * ar + ai * ai;
    }
    const inv = n2 > 0 ? 1 / Math.sqrt(n2) : 1;
    for (let r = 0; r < m; r++) { zr[r] *= inv; zi[r] *= inv; }
    eigs.push({ re, im, zr, zi });
  }
  return { eigs, converged: nn < 0 };
}
