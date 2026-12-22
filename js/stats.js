// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
// Statistics and curve fitting. No dependencies; runs in the browser and in Node.
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.BioStats = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const sum = a => a.reduce((s, v) => s + v, 0);
  const mean = a => sum(a) / a.length;
  const variance = a => {
    const m = mean(a);
    return sum(a.map(v => (v - m) ** 2)) / (a.length - 1);
  };
  const sd = a => Math.sqrt(variance(a));
  const median = a => {
    const s = [...a].sort((p, q) => p - q), h = s.length >> 1;
    return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2;
  };

  /* ---------- distributions ---------- */

  // Lanczos approximation (g = 7, n = 9)
  const LANCZOS = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  function lgamma(x) {
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1;
    let a = LANCZOS[0];
    const t = x + 7.5;
    for (let i = 1; i < 9; i++) a += LANCZOS[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }

  // Regularised incomplete beta I_x(a, b), continued fraction (modified Lentz).
  // y = 1 - x can be passed separately to keep precision when x is close to 1.
  function betaInc(x, a, b, y = 1 - x) {
    if (!(x > 0)) return x === 0 ? 0 : NaN;
    if (!(y > 0)) return 1;
    if (x > (a + 1) / (a + b + 2)) return 1 - betaInc(y, b, a, x);
    const front = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
      a * Math.log(x) + b * Math.log(y)) / a;
    const tiny = 1e-300;
    let c = 1, d = 1 - (a + b) * x / (a + 1);
    d = 1 / (Math.abs(d) < tiny ? tiny : d);
    let h = d;
    for (let m = 1; m <= 5000; m++) {
      const m2 = 2 * m;
      let k = m * (b - m) * x / ((a + m2 - 1) * (a + m2));
      d = 1 + k * d; d = 1 / (Math.abs(d) < tiny ? tiny : d);
      c = 1 + k / c; if (Math.abs(c) < tiny) c = tiny;
      h *= d * c;
      k = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1));
      d = 1 + k * d; d = 1 / (Math.abs(d) < tiny ? tiny : d);
      c = 1 + k / c; if (Math.abs(c) < tiny) c = tiny;
      const step = d * c;
      h *= step;
      if (Math.abs(step - 1) < 1e-15) break;
    }
    return front * h;
  }

  // Two-sided p-value of a t statistic.
  function tTwoSided(t, df) {
    if (!isFinite(t)) return Number.isNaN(t) ? NaN : 0;
    const t2 = t * t;
    return betaInc(df / (df + t2), df / 2, 0.5, t2 / (df + t2));
  }
  // Critical value: P(|T| > q) = alpha.
  function tCritical(alpha, df) {
    let lo = 0, hi = 1;
    while (tTwoSided(hi, df) > alpha && hi < 1e12) hi *= 2;
    for (let i = 0; i < 200 && hi - lo > 1e-14 * hi; i++) {
      const mid = (lo + hi) / 2;
      if (tTwoSided(mid, df) > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  // Upper tail of the F distribution.
  function fUpper(F, d1, d2) {
    if (Number.isNaN(F)) return NaN;
    if (F <= 0) return 1;
    if (!isFinite(F)) return 0;
    return betaInc(d2 / (d2 + d1 * F), d2 / 2, d1 / 2, d1 * F / (d2 + d1 * F));
  }

  // Upper regularised incomplete gamma Q(a, x).
  function gammaQ(a, x) {
    if (x <= 0) return 1;
    const front = Math.exp(-x + a * Math.log(x) - lgamma(a));
    if (x < a + 1) {
      let term = 1 / a, s = term;
      for (let n = 1; n < 1000; n++) {
        term *= x / (a + n); s += term;
        if (Math.abs(term) < Math.abs(s) * 1e-16) break;
      }
      return 1 - s * front;
    }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 1000; i++) {
      const an = -i * (i - a);
      b += 2;
      d = 1 / (an * d + b); c = b + an / c;
      h *= d * c;
      if (Math.abs(d * c - 1) < 1e-16) break;
    }
    return front * h;
  }
  const normUpper = z => z >= 0 ? 0.5 * gammaQ(0.5, z * z / 2) : 1 - 0.5 * gammaQ(0.5, z * z / 2);
  const normCdf = z => normUpper(-z);

  // 16-point Gauss-Legendre rule, applied on equal panels.
  const GL = (() => {
    const n = 16, xs = [], ws = [];
    for (let i = 0; i < n; i++) {
      let x = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), dp = 0;
      for (let it = 0; it < 100; it++) {
        let p0 = 1, p1 = x;
        for (let k = 2; k <= n; k++) [p0, p1] = [p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k];
        dp = n * (x * p1 - p0) / (x * x - 1);
        const dx = p1 / dp; x -= dx;
        if (Math.abs(dx) < 1e-16) break;
      }
      xs.push(x); ws.push(2 / ((1 - x * x) * dp * dp));
    }
    return { xs, ws };
  })();
  function integrate(f, a, b, panels) {
    const h = (b - a) / panels;
    let s = 0;
    for (let p = 0; p < panels; p++) {
      const mid = a + (p + 0.5) * h;
      for (let i = 0; i < GL.xs.length; i++) s += GL.ws[i] * f(mid + GL.xs[i] * h / 2);
    }
    return s * h / 2;
  }

  // Upper tail of the studentized range (Tukey) distribution, k groups, df degrees of freedom.
  const PHI_NODES = (() => {
    // fixed nodes for the inner integral over z in [-8, 8]
    const out = [], panels = 8, h = 16 / panels;
    for (let p = 0; p < panels; p++) for (let i = 0; i < 16; i++) {
      const z = -8 + (p + 0.5) * h + GL.xs[i] * h / 2;
      out.push({ z, w: GL.ws[i] * h / 2 * Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI), cdf: normCdf(z) });
    }
    return out;
  })();
  function tukeyUpper(q, k, df) {
    if (!(q > 0)) return Number.isNaN(q) ? NaN : 1;
    // 1 - P(range of k normals < w)
    const rangeUpper = w => {
      let s = 0;
      for (const n of PHI_NODES) {
        // P(all other k-1 values lie within w below z) = (cdf(z) - cdf(z-w))^(k-1)
        s += n.w * (n.cdf - normCdf(n.z - w)) ** (k - 1);
      }
      return Math.max(0, 1 - k * s);
    };
    const logC = Math.log(2) + (df / 2) * Math.log(df / 2) - lgamma(df / 2);
    // s = sample SD / true SD
    const density = s => Math.exp(logC + (df - 1) * Math.log(s) - df * s * s / 2);
    const spread = 9 / Math.sqrt(2 * df);
    const lo = Math.max(0, 1 - spread), hi = 1 + spread;
    const p = integrate(s => density(s) * rangeUpper(q * s), lo, hi, 10);
    return Math.min(1, Math.max(0, p));
  }
  function tukeyCritical(alpha, k, df) {
    let lo = 0, hi = 4;
    while (tukeyUpper(hi, k, df) > alpha && hi < 1e5) hi *= 2;
    for (let i = 0; i < 60 && hi - lo > 1e-9 * hi; i++) {
      const mid = (lo + hi) / 2;
      if (tukeyUpper(mid, k, df) > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /* ---------- tests ---------- */

  function describe(a, alpha = 0.05) {
    const n = a.length, m = mean(a);
    const s = n > 1 ? sd(a) : NaN, sem = s / Math.sqrt(n);
    const half = n > 1 ? tCritical(alpha, n - 1) * sem : NaN;
    return { n, mean: m, sd: s, sem, ci: [m - half, m + half], median: median(a), min: Math.min(...a), max: Math.max(...a) };
  }

  function need(cond, msg) { if (!cond) throw new Error(msg); }

  function tResult(diff, se, df, extra) {
    need(se > 0, 'The values do not vary at all, so a t test cannot be calculated.');
    const t = diff / se, half = tCritical(0.05, df) * se;
    return { t, df, p: tTwoSided(t, df), diff, se, ci: [diff - half, diff + half], ...extra };
  }
  function tOneSample(a, mu) {
    need(a.length >= 2, 'A one-sample t test needs at least 2 values.');
    return tResult(mean(a) - mu, sd(a) / Math.sqrt(a.length), a.length - 1, { d: (mean(a) - mu) / sd(a) });
  }
  function tPaired(a, b) {
    need(a.length === b.length, 'A paired test needs the same number of values in both groups.');
    need(a.length >= 2, 'A paired t test needs at least 2 pairs.');
    return tOneSample(a.map((v, i) => v - b[i]), 0);
  }
  function pooledSd(a, b) {
    return Math.sqrt(((a.length - 1) * variance(a) + (b.length - 1) * variance(b)) / (a.length + b.length - 2));
  }
  function tStudent(a, b) {
    need(a.length >= 2 && b.length >= 2, 'A t test needs at least 2 values in each group.');
    const sp = pooledSd(a, b), diff = mean(a) - mean(b);
    return tResult(diff, sp * Math.sqrt(1 / a.length + 1 / b.length), a.length + b.length - 2, { d: diff / sp });
  }
  function tWelch(a, b) {
    need(a.length >= 2 && b.length >= 2, 'A t test needs at least 2 values in each group.');
    const u = variance(a) / a.length, v = variance(b) / b.length, diff = mean(a) - mean(b);
    const df = (u + v) ** 2 / (u * u / (a.length - 1) + v * v / (b.length - 1));
    return tResult(diff, Math.sqrt(u + v), df, { d: diff / pooledSd(a, b) });
  }

  // Midranks of the pooled values, and the tie term sum(t^3 - t).
  function rank(values) {
    const idx = values.map((v, i) => i).sort((i, j) => values[i] - values[j]);
    const ranks = new Array(values.length);
    let ties = 0;
    for (let i = 0; i < idx.length;) {
      let j = i;
      while (j + 1 < idx.length && values[idx[j + 1]] === values[idx[i]]) j++;
      const t = j - i + 1;
      ties += t ** 3 - t;
      for (let k = i; k <= j; k++) ranks[idx[k]] = (i + j) / 2 + 1;
      i = j + 1;
    }
    return { ranks, ties };
  }
  function mannWhitney(a, b) {
    const n = a.length, m = b.length;
    need(n >= 1 && m >= 1 && n + m >= 3, 'The Mann-Whitney test needs values in both groups.');
    const { ranks, ties } = rank([...a, ...b]);
    const U = sum(ranks.slice(0, n)) - n * (n + 1) / 2;
    const Umax = Math.max(U, n * m - U);
    if (ties === 0 && n * m <= 2500) {
      // Exact: count arrangements giving each U (coefficients of the Gaussian binomial).
      let f = new Float64Array(n * m + 1); f[0] = 1;
      for (let i = 1; i <= n; i++) {
        // multiply by (1 - q^(m+i)), then divide by (1 - q^i)
        for (let u = n * m; u >= m + i; u--) f[u] -= f[u - m - i];
        for (let u = i; u <= n * m; u++) f[u] += f[u - i];
      }
      // Use the lower tail, which equals the upper tail by symmetry
      let tail = 0, total = 0;
      for (let u = 0; u <= n * m; u++) { total += f[u]; if (u <= n * m - Umax) tail += f[u]; }
      return { U, p: Math.min(1, 2 * tail / total), exact: true };
    }
    const N = n + m;
    const s = Math.sqrt(n * m / 12 * ((N + 1) - ties / (N * (N - 1))));
    need(s > 0, 'All values are identical, so the test cannot be calculated.');
    const z = (Umax - n * m / 2 - 0.5) / s;
    return { U, p: Math.min(1, 2 * normUpper(z)), exact: false };
  }

  function anova(groups) {
    const k = groups.length, all = groups.flat(), N = all.length;
    need(k >= 2, 'ANOVA needs at least 2 groups.');
    need(groups.every(g => g.length >= 2), 'ANOVA needs at least 2 values in every group.');
    const g = mean(all);
    const ssb = sum(groups.map(x => x.length * (mean(x) - g) ** 2));
    const ssw = sum(groups.map(x => { const m = mean(x); return sum(x.map(v => (v - m) ** 2)); }));
    need(ssw > 0, 'The values within each group do not vary at all, so ANOVA cannot be calculated.');
    const df1 = k - 1, df2 = N - k, F = (ssb / df1) / (ssw / df2);
    return { F, df1, df2, p: fUpper(F, df1, df2), ssb, ssw, msw: ssw / df2, eta2: ssb / (ssb + ssw) };
  }
  // Tukey HSD (Tukey-Kramer when group sizes differ).
  function tukey(groups) {
    const { msw, df2 } = anova(groups), k = groups.length, out = [];
    const crit = tukeyCritical(0.05, k, df2);
    for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) {
      const diff = mean(groups[i]) - mean(groups[j]);
      const se = Math.sqrt(msw / 2 * (1 / groups[i].length + 1 / groups[j].length));
      out.push({ i, j, diff, p: tukeyUpper(Math.abs(diff) / se, k, df2), ci: [diff - crit * se, diff + crit * se] });
    }
    return out;
  }

  /* ---------- least squares ---------- */

  // Invert a symmetric positive definite matrix after scaling its diagonal to 1.
  // Returns null when the matrix is numerically singular.
  function invertSPD(A) {
    const n = A.length, s = A.map((r, i) => Math.sqrt(r[i]));
    if (s.some(v => !(v > 0) || !isFinite(v))) return null;
    const L = A.map(r => r.map(() => 0));
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      let v = A[i][j] / (s[i] * s[j]);
      for (let k = 0; k < j; k++) v -= L[i][k] * L[j][k];
      if (i === j) { if (!(v > 1e-13)) return null; L[i][i] = Math.sqrt(v); }
      else L[i][j] = v / L[j][j];
    }
    const inv = A.map(r => r.map(() => 0));
    for (let c = 0; c < n; c++) {
      const y = [];
      for (let i = 0; i < n; i++) {
        let v = i === c ? 1 : 0;
        for (let k = 0; k < i; k++) v -= L[i][k] * y[k];
        y[i] = v / L[i][i];
      }
      for (let i = n - 1; i >= 0; i--) {
        let v = y[i];
        for (let k = i + 1; k < n; k++) v -= L[k][i] * inv[k][c];
        inv[i][c] = v / L[i][i];
      }
    }
    return inv.map((r, i) => r.map((v, j) => v / (s[i] * s[j])));
  }

  // Weighted nonlinear least squares, Levenberg-Marquardt.
  // f(x, p) -> y; starts: list of start vectors; fixed: {index: value}; w: weights.
  // inside(p) -> false marks parameters that make no sense; the search never goes there.
  function fit({ f, x, y, starts, w, fixed = {}, inside = () => true }) {
    const n = x.length, np = starts[0].length;
    const W = w || x.map(() => 1);
    const free = [...Array(np).keys()].filter(i => !(i in fixed));
    const k = free.length;
    need(n > k, `This curve has ${k} values to estimate, so it needs at least ${k + 1} data points. You have ${n}.`);
    const ssr = p => {
      if (!inside(p)) return Infinity;
      let s = 0;
      for (let i = 0; i < n; i++) s += W[i] * (y[i] - f(x[i], p)) ** 2;
      return isFinite(s) ? s : Infinity;
    };
    const jacobian = p => {
      const cols = free.map(j => {
        const h = 6e-6 * Math.max(Math.abs(p[j]), 1e-8), a = [...p], b = [...p];
        a[j] += h; b[j] -= h;
        return x.map(xi => (f(xi, a) - f(xi, b)) / (a[j] - b[j]));
      });
      return cols;
    };
    const normal = (p, J) => {
      const r = x.map((xi, i) => y[i] - f(xi, p));
      const A = free.map((_, a) => free.map((_, b) => { let s = 0; for (let i = 0; i < n; i++) s += W[i] * J[a][i] * J[b][i]; return s; }));
      const g = free.map((_, a) => { let s = 0; for (let i = 0; i < n; i++) s += W[i] * J[a][i] * r[i]; return s; });
      return { A, g };
    };
    const scaleY = sum(y.map((v, i) => W[i] * v * v)) || 1;

    let best = null;
    for (const start of starts) {
      let p = start.map((v, i) => i in fixed ? fixed[i] : v), S = ssr(p);
      if (!isFinite(S)) continue;
      let lambda = 1e-3, converged = false, iter = 0;
      const damp = free.map(() => 0); // largest curvature seen so far, as in MINPACK
      for (; iter < 500; iter++) {
        const { A, g } = normal(p, jacobian(p));
        A.forEach((row, i) => { damp[i] = Math.max(damp[i], row[i]); });
        let moved = false;
        for (let tries = 0; tries < 40; tries++) {
          const M = A.map((r, i) => r.map((v, j) => i === j ? v + lambda * (damp[i] || 1) : v));
          const inv = invertSPD(M);
          if (inv) {
            const step = inv.map(r => sum(r.map((v, j) => v * g[j])));
            const q = [...p];
            free.forEach((j, i) => { q[j] += step[i]; });
            const T = ssr(q);
            if (T <= S) {
              const small = free.every((j, i) => Math.abs(step[i]) <= 1e-10 * (Math.abs(p[j]) + 1e-10));
              const flat = S - T <= 1e-14 * S;
              p = q; S = T; lambda = Math.max(lambda / 10, 1e-14); moved = true;
              if (small || flat && lambda < 1e-6 || S <= 1e-28 * scaleY) converged = true;
              break;
            }
          }
          lambda *= 10;
          if (lambda > 1e14) break;
        }
        if (!moved) { converged = true; break; } // no downhill step left: at a minimum
        if (converged) break;
      }
      if (p.every(isFinite) && (!best || S < best.S)) best = { p, S, converged };
    }
    need(best, 'No curve could be fitted to these points. Check the data, or try another curve.');

    const { A } = normal(best.p, jacobian(best.p));
    const inv = !k ? [] : best.converged ? invertSPD(A) : null, df = n - k, s2 = best.S / df;
    const cov = Array.from({ length: np }, () => Array(np).fill(0));
    if (inv) free.forEach((a, i) => free.forEach((b, j) => { cov[a][b] = inv[i][j] * s2; }));
    const se = best.p.map((_, i) => i in fixed ? 0 : inv ? Math.sqrt(cov[i][i]) : NaN);
    const tc = tCritical(0.05, df);
    const W1 = sum(W), my = sum(y.map((v, i) => W[i] * v)) / W1;
    const sst = sum(y.map((v, i) => W[i] * (v - my) ** 2));
    const K = k + 1;
    return {
      params: best.p, se, cov, df, n, k, ssr: best.S, tc,
      ci: best.p.map((v, i) => [v - tc * se[i], v + tc * se[i]]),
      syx: Math.sqrt(s2), r2: sst > 0 ? 1 - best.S / sst : NaN,
      aicc: n - K - 1 > 0 ? n * Math.log(best.S / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1) : NaN,
      determined: !!inv, fixed, predict: v => f(v, best.p)
    };
  }

  /* ---------- models ---------- */

  const uniq = a => [...new Set(a)].sort((p, q) => p - q);
  const pow10 = v => Math.pow(10, v);

  // Four-parameter logistic. p = [bottom, top, log10(midpoint), slope]; x is a plain dose, 0 allowed.
  function logistic4(x, [bottom, top, logC, h]) {
    if (x === 0) return h > 0 ? bottom : h < 0 ? top : (top + bottom) / 2;
    return bottom + (top - bottom) / (1 + pow10((logC - Math.log10(x)) * h));
  }
  function logistic4Starts(x, y) {
    const pos = uniq(x.filter(v => v > 0)).map(Math.log10);
    const lo = pos[0], hi = pos[pos.length - 1], min = Math.min(...y), max = Math.max(...y), out = [];
    const mid = x.map((v, i) => i).sort((a, b) => x[a] - x[b]);
    const third = Math.max(1, Math.floor(mid.length / 3));
    const rising = mean(mid.slice(-third).map(i => y[i])) >= mean(mid.slice(0, third).map(i => y[i]));
    for (const q of [0.15, 0.3, 0.5, 0.7, 0.85]) for (const h of [0.6, 1, 2.5, 8])
      out.push([min, max, lo + q * (hi - lo), rising ? h : -h]);
    return out;
  }
  function fitLogistic4(x, y, { w, fixed = {} } = {}) {
    need(x.every(v => v >= 0), 'Doses and concentrations cannot be negative.');
    need(uniq(x.filter(v => v > 0)).length >= 3, 'This curve needs at least 3 different doses above zero.');
    const lx = x.filter(v => v > 0).map(Math.log10), lo = Math.min(...lx) - 4, hi = Math.max(...lx) + 4;
    let r = fit({ f: logistic4, x, y, w, fixed, starts: logistic4Starts(x, y),
      inside: p => p[2] > lo && p[2] < hi && Math.abs(p[3]) < 50 });
    // A midpoint pushed to the edge of the search range, or a near-vertical step, is not a real estimate.
    if (r.params[2] < lo + 0.5 || r.params[2] > hi - 0.5 || Math.abs(r.params[3]) > 45)
      r = { ...r, determined: false, se: r.se.map((v, i) => i in fixed ? 0 : NaN), ci: r.ci.map((c, i) => i in fixed ? c : [NaN, NaN]) };
    // The curve is unchanged by swapping bottom and top and flipping the slope sign.
    // Report the version in which bottom is below top.
    if (r.params[0] > r.params[1] && !(0 in fixed) && !(1 in fixed) && !(3 in fixed)) {
      const o = [1, 0, 2, 3], sg = [1, 1, 1, -1];
      const params = o.map((j, i) => sg[i] * r.params[j]);
      r = { ...r, params, se: o.map(j => r.se[j]),
        cov: o.map((a, i) => o.map((b, j) => sg[i] * sg[j] * r.cov[a][b])),
        ci: params.map((v, i) => [v - r.tc * r.se[o[i]], v + r.tc * r.se[o[i]]]),
        predict: v => logistic4(v, params) };
    }
    return r;
  }
  // Dose at which a fitted logistic reaches response v (NaN if it never does).
  function invertLogistic4([bottom, top, logC, h], v) {
    const ratio = (top - v) / (v - bottom);
    return ratio > 0 && h !== 0 ? pow10(logC - Math.log10(ratio) / h) : NaN;
  }

  const kinetics = {
    mm: { names: ['Vmax', 'Km'], f: (s, [V, K]) => V * s / (K + s) },
    hill: { names: ['Vmax', 'K0.5', 'n'], f: (s, [V, K, h]) => s === 0 ? 0 : K > 0 ? V / (1 + (K / s) ** h) : NaN },
    inhib: { names: ['Vmax', 'Km', 'Ki'], f: (s, [V, K, Ki]) => V * s / (K + s * (1 + s / Ki)) }
  };
  function fitKinetics(model, x, y, { w } = {}) {
    need(x.every(v => v >= 0), 'Substrate concentrations cannot be negative.');
    const pos = uniq(x.filter(v => v > 0));
    need(pos.length >= (model === 'mm' ? 2 : 3), 'This model needs more different substrate concentrations.');
    const V = Math.max(...y), hi = pos[pos.length - 1], starts = [];
    for (const q of [0.03, 0.1, 0.3, 1, 3]) {
      if (model === 'mm') starts.push([V * (1 + q), q * hi]);
      if (model === 'hill') for (const h of [0.7, 1, 2, 4]) starts.push([V * 1.1, q * hi, h]);
      if (model === 'inhib') for (const r of [0.3, 1, 5]) starts.push([V * 1.5, q * hi, r * hi]);
    }
    const r = fit({ f: kinetics[model].f, x, y, w, starts });
    need(model !== 'inhib' || r.params[2] > 0, 'There is no sign of substrate inhibition in these points. Use Michaelis-Menten instead.');
    need(r.params.every(v => v > 0), 'This model does not fit these points: the best fit has a negative constant. Check the data, or try another model.');
    return r;
  }

  // Polynomial / line through the origin, as standard curves.
  const linear = {
    line: { f: (x, p) => p[0] + p[1] * x, np: 2 },
    origin: { f: (x, p) => p[0] * x, np: 1 },
    quad: { f: (x, p) => p[0] + p[1] * x + p[2] * x * x, np: 3 }
  };
  // Linear in their parameters, so the general fitter reaches the exact solution in a few steps.
  function fitLinear(kind, x, y, { w } = {}) {
    const m = linear[kind], need1 = m.np === 3 ? 3 : m.np;
    need(uniq(x).length >= need1, `This curve needs at least ${need1} different concentrations.`);
    const r = fit({ f: m.f, x, y, w, starts: [Array(m.np).fill(0).map((_, i) => i === m.np - 1 ? 1e-3 : 1)] });
    return r;
  }

  // Concentration(s) for a measured response on a standard curve, within [lo, hi] where possible.
  // Returns {x, status}: ok | below | above | none | ambiguous
  function backCalculate(kind, params, v, lo, hi) {
    const place = x => ({ x, status: x < lo * (1 - 1e-9) ? 'below' : x > hi * (1 + 1e-9) ? 'above' : 'ok' });
    if (kind === 'line') return params[1] ? place((v - params[0]) / params[1]) : { x: NaN, status: 'none' };
    if (kind === 'origin') return params[0] ? place(v / params[0]) : { x: NaN, status: 'none' };
    if (kind === '4pl') { const x = invertLogistic4(params, v); return isFinite(x) ? place(x) : { x: NaN, status: 'none' }; }
    const [c, b, a] = [params[0] - v, params[1], params[2]];
    if (a === 0) return place(-c / b);
    const disc = b * b - 4 * a * c;
    if (disc < 0) return { x: NaN, status: 'none' };
    const q = -(b + (b < 0 ? -1 : 1) * Math.sqrt(disc)) / 2;
    const roots = [q / a, q === 0 ? 0 : c / q];
    const inside = roots.filter(r => place(r).status === 'ok');
    if (inside.length === 2 && Math.abs(roots[0] - roots[1]) > 1e-9 * hi) return { x: NaN, status: 'ambiguous' };
    if (inside.length) return place(inside[0]);
    const near = roots.sort((p, r) => Math.min(Math.abs(p - lo), Math.abs(p - hi)) - Math.min(Math.abs(r - lo), Math.abs(r - hi)))[0];
    return place(near);
  }
  // 95% CI of a concentration read from an unweighted straight line (m replicate readings).
  function linearInverseCI(r, x, x0, m) {
    const [, b] = r.params, mx = mean(x), sxx = sum(x.map(v => (v - mx) ** 2));
    const se = r.syx / Math.abs(b) * Math.sqrt(1 / m + 1 / r.n + (x0 - mx) ** 2 / sxx);
    return [x0 - r.tc * se, x0 + r.tc * se];
  }

  return { sum, mean, sd, median, variance, lgamma, betaInc, tTwoSided, tCritical, fUpper, normCdf, normUpper,
    tukeyUpper, tukeyCritical, describe, tOneSample, tPaired, tStudent, tWelch, mannWhitney, anova, tukey,
    fit, logistic4, fitLogistic4, invertLogistic4, kinetics, fitKinetics, linear, fitLinear, backCalculate, linearInverseCI, uniq };
});
