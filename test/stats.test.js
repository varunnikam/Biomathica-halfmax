// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const S = require('../js/stats.js');
const R = require('./reference.json');

function close(got, want, rel, what, abs = 0) {
  assert.ok(Math.abs(got - want) <= rel * Math.abs(want) + abs, `${what}: got ${got}, expected ${want}`);
}
const each = (got, want, rel, what) => want.forEach((v, i) => close(got[i], v, rel, `${what}[${i}]`));

test('distribution tails match SciPy', () => {
  for (const [t, df, p] of R.t) close(S.tTwoSided(t, df), p, 1e-9, `t ${t} df ${df}`);
  for (const [a, df, q] of R.tcrit) close(S.tCritical(a, df), q, 1e-9, `t critical ${df}`);
  for (const [F, a, b, p] of R.f) close(S.fUpper(F, a, b), p, 1e-9, `F ${F} ${a} ${b}`);
  for (const [z, p] of R.norm) close(S.normUpper(z), p, 1e-9, `normal ${z}`);
  for (const [q, k, df, p] of R.tukey) close(S.tukeyUpper(q, k, df), p, 1e-6, `Tukey ${q} ${k} ${df}`, 1e-9);
});

test('two-group tests match SciPy', () => {
  for (const g of R.groups) {
    const flat = r => [r.t, r.df, r.p, ...r.ci];
    each(flat(S.tWelch(g.a, g.b)), g.welch, 1e-8, 'Welch');
    each(flat(S.tStudent(g.a, g.b)), g.student, 1e-8, 'Student');
    each(flat(S.tPaired(g.a.slice(0, g.m), g.b.slice(0, g.m))), g.paired, 1e-8, 'paired');
    each(flat(S.tOneSample(g.a, 9.5)), g.one, 1e-8, 'one sample');
    const u = S.mannWhitney(g.a, g.b);
    each([u.U, u.p], g.mw, 1e-9, 'Mann-Whitney');
  }
});

test('ANOVA and Tukey HSD match SciPy', () => {
  for (const a of R.anova) {
    const r = S.anova(a.g);
    close(r.F, a.F, 1e-9, 'F'); close(r.p, a.p, 1e-8, 'p');
    S.tukey(a.g).forEach((t, i) => {
      const [, , diff, p, lo, hi] = a.pairs[i];
      close(t.diff, diff, 1e-9, 'difference', 1e-12); close(t.p, p, 1e-6, 'Tukey p', 1e-8);
      close(t.ci[0], lo, 1e-5, 'Tukey low', 1e-5); close(t.ci[1], hi, 1e-5, 'Tukey high', 1e-5);
    });
  }
});

test('Tukey with two groups equals the pooled t test', () => {
  const g = R.groups[0];
  close(S.tukey([g.a, g.b])[0].p, S.tStudent(g.a, g.b).p, 1e-7, 'p');
});

test('logistic fits match SciPy curve_fit', () => {
  for (const c of R.logistic) {
    const r = S.fitLogistic4(c.x, c.y, { w: c.w });
    each(r.params, c.params, 2e-5, 'parameter'); each(r.se, c.se, 1e-3, 'standard error');
  }
});

test('enzyme kinetics fits match SciPy curve_fit', () => {
  for (const c of R.kinetics) {
    const r = S.fitKinetics(c.model, c.x, c.y);
    each(r.params, c.params, 2e-5, c.model); each(r.se, c.se, 1e-3, `${c.model} SE`);
  }
});

test('straight and quadratic standard curves match statsmodels', () => {
  for (const c of R.linear) {
    const r = S.fitLinear(c.kind, c.x, c.y, { w: c.w });
    each(r.params, c.params, 1e-6, c.kind); each(r.se, c.se, 1e-6, `${c.kind} SE`);
    close(r.ssr, c.ssr, 1e-9, 'SSR'); if (c.r2 !== null) close(r.r2, c.r2, 1e-9, 'R2');
  }
});

// Puromycin data shipped with R (Bates & Watts 1988). Expected values are printed by R's own nls example.
test('Michaelis-Menten matches the published R nls output', () => {
  const x = [.02, .02, .06, .06, .11, .11, .22, .22, .56, .56, 1.1, 1.1];
  const y = [76, 47, 97, 107, 123, 139, 159, 152, 191, 201, 207, 200];
  const r = S.fitKinetics('mm', x, y);
  each(r.params, [212.7, 0.06412], 3e-4, 'parameter'); each(r.se, [6.947, 0.008281], 2e-4, 'SE');
  close(r.syx, 10.93, 5e-4, 'residual SE');
});

// Certified values from the NIST Statistical Reference Datasets (nonlinear regression).
test('general fitter reaches NIST certified values', () => {
  const x1 = [77.6, 114.9, 141.1, 190.8, 239.9, 289, 332.8, 378.4, 434.8, 477.3, 536.8, 593.1, 689.1, 760];
  const y1 = [10.07, 14.73, 17.94, 23.93, 29.61, 35.18, 40.02, 44.82, 50.76, 55.05, 61.01, 66.4, 75.47, 81.78];
  for (const start of [[500, 1e-4], [250, 5e-4]]) {
    const r = S.fit({ f: (x, b) => b[0] * (1 - Math.exp(-b[1] * x)), x: x1, y: y1, starts: [start] });
    each(r.params, [2.3894212918e2, 5.5015643181e-4], 1e-6, 'Misra1a');
    each(r.se, [2.7070075241, 7.2668688436e-6], 1e-5, 'Misra1a SE');
    close(r.ssr, 1.2455138894e-1, 1e-8, 'Misra1a SSR');
  }
  const y2 = [16.08, 33.83, 65.8, 97.2, 191.55, 326.2, 386.87, 520.53, 590.03, 651.92, 724.93, 699.56, 689.96, 637.56, 717.41];
  for (const start of [[100, 10, 1, 1], [700, 5, .75, 1.3]]) {
    const r = S.fit({ f: (x, b) => b[0] / (1 + Math.exp(b[1] - b[2] * x)) ** (1 / b[3]), x: y2.map((_, i) => i + 1), y: y2, starts: [start] });
    each(r.params, [6.9964151270e2, 5.2771253025, 7.5962938329e-1, 1.2792483859], 1e-5, 'Rat43');
    each(r.se, [1.6302297817e1, 2.0828735829, 1.9566123451e-1, 6.8761936385e-1], 1e-4, 'Rat43 SE');
    close(r.ssr, 8.786404908e3, 1e-8, 'Rat43 SSR');
  }
});

test('back-calculation returns the concentration that made the reading', () => {
  const cases = { line: [.1, .02], origin: [.02], quad: [.05, 9e-4, -5e-8], '4pl': [.05, 2.4, 2.1, 1.3] };
  const f = { line: S.linear.line.f, origin: S.linear.origin.f, quad: S.linear.quad.f, '4pl': S.logistic4 };
  for (const [kind, p] of Object.entries(cases)) for (const x of [15, 300, 1999]) {
    const b = S.backCalculate(kind, p, f[kind](x, p), 10, 2000);
    close(b.x, x, 1e-7, kind); assert.equal(b.status, 'ok');
  }
  assert.equal(S.backCalculate('line', [0, 1], 50, 0, 20).status, 'above');
  assert.equal(S.backCalculate('line', [0, 1], -3, 0, 20).status, 'below');
  assert.equal(S.backCalculate('4pl', cases['4pl'], 3, 10, 2000).status, 'none');
  assert.equal(S.backCalculate('quad', [0, 4, -1], 3, 0, 4).status, 'ambiguous');
});

test('fixing the plateaus keeps them fixed', () => {
  const c = R.logistic[1], r = S.fitLogistic4(c.x, c.y, { fixed: { 0: 0, 1: 100 } });
  assert.deepEqual(r.params.slice(0, 2), [0, 100]); assert.equal(r.k, 2);
});

test('impossible requests give a clear error', () => {
  assert.throws(() => S.tWelch([1, 1], [1, 1]), /do not vary/);
  assert.throws(() => S.tPaired([1, 2], [1]), /same number/);
  assert.throws(() => S.fitLogistic4([1, 2, 3, 4], [1, 2, 3, 4]), /at least 5 data points/);
  assert.throws(() => S.fitKinetics('mm', [-1, 2, 3], [1, 2, 3]), /negative/);
});
