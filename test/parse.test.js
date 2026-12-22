// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const P = require('../js/parse.js');

test('numbers in English and European styles', () => {
  const v = s => P.number(s)?.value ?? null;
  assert.deepEqual(['1.5', '1,5', '-2', '\u22122', '.5', '1e-3', '1,234.5', '1.234,5', '1,234,567'].map(v), [1.5, 1.5, -2, -2, .5, .001, 1234.5, 1234.5, 1234567]);
  assert.deepEqual(['', 'n.d.', '<0.1', '1.2.3', '0x10', 'Infinity', '5 mg'].map(v), Array(7).fill(null));
});
test('columns from tabs, semicolons, commas and spaces', () => {
  const want = [[1, 2.5], [3, 4.5]];
  for (const t of ['1\t2.5\n3\t4.5', '1\t2,5\r\n3\t4,5', '1;2,5\n3;4,5', '1,2.5\n3,4.5', '1, 2.5\n3, 4.5', '1 2.5\n3 4.5', '1 2,5\n3 4,5', '\n1\t2.5\n\n3\t4.5\n'])
    assert.deepEqual(P.table(t).rows, want, JSON.stringify(t));
});
test('things that are not numbers are reported, not hidden', () => {
  const t = P.table('x\ty\n1\tn.d.\n2\t5');
  assert.deepEqual(t.rows, [[1, null], [2, 5]]); assert.match(t.notes[0], /n\.d\..*line 2/);
  assert.match(P.table('1\t2,5').notes[0], /decimal/);
  assert.match(P.xy('d\ty\nhigh\t3\n1\t2', 'one').notes.join(), /no usable first column/);
});
test('repeats and separate curves', () => {
  const t = 'dose\tA\tA\tB\n1\t10\t11\t20\n2\t12\t\t22';
  assert.deepEqual(P.xy(t, 'one').series[0].y, [10, 11, 20, 12, 22]);
  const m = P.xy(t, 'many').series;
  assert.deepEqual(m.map(s => [s.name, s.x, s.y]), [['A', [1, 1, 2], [10, 11, 12]], ['B', [1, 2], [20, 22]]]);
});
test('groups of unequal size, and row positions kept for pairing', () => {
  const g = P.groups('a\tb\n1\t4\n\t5\n3\t').groups;
  assert.deepEqual(g.map(q => q.values), [[1, 3], [4, 5]]); assert.deepEqual(g[0].column, [1, null, 3]);
});
test('samples', () => {
  const r = P.samples('Sample\tDilution\tRead\nS 1\t10\t0.5\t0.6\nS 2\t\t0.4\nS 3\t1\tbad');
  assert.deepEqual(r.samples, [{ name: 'S 1', dilution: 10, readings: [.5, .6] }]); assert.equal(r.notes.length, 2);
  assert.deepEqual(P.samples('S1, 2, 0.4').samples, [{ name: 'S1', dilution: 2, readings: [.4] }]);
});
