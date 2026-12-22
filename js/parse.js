// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
// Turns pasted text (Excel, CSV, typed columns) into numbers. Nothing is dropped silently.
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.BioParse = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Reads one cell. Accepts 1.5, 1,5 (decimal comma), 1,234.5, 1.234,5, 1e-3.
  // Returns {value} or {value, comma: true} when a comma was read as the decimal sign, else null.
  function number(cell) {
    let s = cell.trim().replace(/\u2212/g, '-').replace(/[\u00a0\u202f]/g, '');
    let comma = false;
    if (/^[+-]?\d{1,3}(,\d{3})+\.\d+$/.test(s) || /^[+-]?\d{1,3}(,\d{3}){2,}$/.test(s)) s = s.replace(/,/g, '');
    else if (/^[+-]?\d{1,3}(\.\d{3})+,\d+$/.test(s)) { s = s.replace(/\./g, '').replace(',', '.'); comma = true; }
    else if (/^[+-]?\d*,\d+(e[+-]?\d+)?$/i.test(s)) { s = s.replace(',', '.'); comma = true; }
    if (!/^[+-]?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/i.test(s)) return null;
    const value = Number(s);
    return isFinite(value) ? { value, comma } : null;
  }

  function lines(text) {
    return text.replace(/\r\n?/g, '\n').split('\n').map((t, i) => ({ t: t.replace(/ +$/, ''), n: i + 1 })).filter(l => l.t.trim());
  }

  function delimiter(rows, allowSpaces) {
    if (rows.some(r => r.t.includes('\t'))) return '\t';
    if (rows.some(r => r.t.includes(';'))) return ';';
    if (!allowSpaces) return ',';
    if (!rows.some(r => r.t.includes(','))) return ' ';
    // "1,5 2,3" is two decimal commas; "1, 2" and "1,2" are comma-separated columns.
    const numeric = rows.filter(r => /^[\s\d.,eE+-]+$/.test(r.t));
    const spaced = numeric.length && numeric.every(r => /\s/.test(r.t.trim()) && !/,(\s|$)/.test(r.t));
    return spaced ? ' ' : ',';
  }
  const split = (t, d) => (d === ' ' ? t.trim().split(/\s+/) : t.split(d)).map(c => c.trim().replace(/^"(.*)"$/, '$1'));

  // Rectangular table with an optional heading row.
  // -> {headings, rows: [[number|null]], notes: [string]}
  function table(text) {
    const ls = lines(text), notes = [];
    if (!ls.length) return { headings: [], rows: [], notes };
    const d = delimiter(ls, true);
    // A space-separated heading row may still contain names with spaces; tabs or commas avoid that.
    let cells = ls.map(l => ({ n: l.n, c: split(l.t, d) })), headings = null;
    if (cells[0].c.some(c => c && !number(c))) headings = cells.shift().c;
    const width = Math.max(...cells.map(r => r.c.length), headings ? headings.length : 0, 1);
    let comma = false;
    const bad = [];
    const rows = cells.map(r => Array.from({ length: width }, (_, j) => {
      const c = r.c[j];
      if (c === undefined || c === '') return null;
      const v = number(c);
      if (!v) { bad.push(`"${c}" (line ${r.n})`); return null; }
      comma = comma || v.comma;
      return v.value;
    }));
    if (bad.length) notes.push(`Left out because ${bad.length === 1 ? 'it is not a number' : 'they are not numbers'}: ${bad.slice(0, 6).join(', ')}${bad.length > 6 ? ` and ${bad.length - 6} more` : ''}.`);
    if (comma) notes.push('Commas were read as decimal signs, so 1,5 means 1.5.');
    return { headings: Array.from({ length: width }, (_, j) => headings && headings[j] ? headings[j] : ''), rows, notes };
  }

  // x in the first column, readings in the rest.
  // mode 'one': every reading belongs to one curve. mode 'many': one curve per heading, same heading = replicates.
  function xy(text, mode) {
    const t = table(text), series = new Map();
    let missing = 0;
    for (const r of t.rows) {
      if (r[0] === null) { if (r.slice(1).some(v => v !== null)) missing++; continue; }
      r.slice(1).forEach((v, j) => {
        const name = mode === 'many' ? t.headings[j + 1] || `Column ${j + 2}` : '';
        if (!series.has(name)) series.set(name, { name, x: [], y: [] });
        if (v !== null) { series.get(name).x.push(r[0]); series.get(name).y.push(v); }
      });
    }
    if (missing) t.notes.push(`${missing} row${missing > 1 ? 's have' : ' has'} no usable first column and ${missing > 1 ? 'were' : 'was'} left out.`);
    return { series: [...series.values()].filter(s => s.x.length), xName: t.headings[0] || '', notes: t.notes };
  }

  function groups(text) {
    const t = table(text), width = t.headings.length;
    const list = Array.from({ length: width }, (_, j) => ({ name: t.headings[j] || `Group ${j + 1}`, column: t.rows.map(r => r[j]) }))
      .map(g => ({ ...g, values: g.column.filter(v => v !== null) })).filter(g => g.values.length);
    return { groups: list, notes: t.notes };
  }

  // Lines of: name, dilution factor, reading, reading, ...
  function samples(text) {
    const ls = lines(text), notes = [], out = [];
    const d = delimiter(ls, false);
    ls.forEach((l, i) => {
      const c = split(l.t, d);
      const nums = c.slice(1).map(v => v === '' ? null : number(v));
      if (i === 0 && c.length > 1 && !nums.some(Boolean)) return; // heading row
      const badCell = c.slice(1).find((v, j) => v !== '' && !nums[j]);
      const readings = nums.slice(1).filter(Boolean).map(v => v.value);
      if (badCell !== undefined) notes.push(`Line ${l.n} was left out: "${badCell}" is not a number.`);
      else if (!nums[0] || !(nums[0].value > 0) || !readings.length) notes.push(`Line ${l.n} was left out: it needs a name, a dilution factor (1 if not diluted) and at least one reading, separated by tabs or commas.`);
      else out.push({ name: c[0] || `Sample ${out.length + 1}`, dilution: nums[0].value, readings });
    });
    return { samples: out, notes };
  }

  return { number, table, xy, groups, samples };
});
