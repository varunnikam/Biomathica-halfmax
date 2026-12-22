// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
(function () {
  'use strict';
  const S = window.BioStats, P = window.BioParse, G = window.BioPlot, esc = G.esc;
  const $ = id => document.getElementById(id);

  function fmt(v, digits = 4) {
    if (v === null || v === undefined || Number.isNaN(v)) return 'not available';
    if (!isFinite(v)) return v > 0 ? 'no upper limit' : 'no lower limit';
    if (v === 0) return '0';
    const a = Math.abs(v);
    const s = a < 1e-4 || a >= 1e7 ? v.toExponential(digits - 1) : a >= 10 ** digits ? String(Math.round(v)) : String(+v.toPrecision(digits));
    return s.replace('-', '\u2212').replace('e+', 'e');
  }
  const range = ([a, b]) => Number.isNaN(a) || Number.isNaN(b) ? 'not available' : `${fmt(a)} to ${fmt(b)}`;
  const pText = p => p < 0.0001 ? '< 0.0001' : p > 0.9999 ? '> 0.9999' : fmt(p, 3);
  const pEq = p => { const t = pText(p); return /^[<>]/.test(t) ? `p ${t}` : `p = ${t}`; };

  /* ---------- examples (made-up numbers) ---------- */
  const EXAMPLES = {
    standard: { data: 'BSA (µg/mL)\tA562 rep 1\tA562 rep 2\tA562 rep 3\n0\t0.092\t0.095\t0.090\n125\t0.201\t0.209\t0.197\n250\t0.318\t0.306\t0.314\n500\t0.531\t0.545\t0.522\n750\t0.742\t0.731\t0.756\n1000\t0.938\t0.955\t0.927\n1500\t1.329\t1.301\t1.342\n2000\t1.671\t1.702\t1.655',
      samples: 'Sample\tDilution\tRep 1\tRep 2\nLysate A\t10\t0.612\t0.598\nLysate B\t10\t0.874\t0.891\nLysate C\t5\t1.902\t1.915' },
    kinetics: { data: '[S] (mM)\tControl\tControl\tWith inhibitor\tWith inhibitor\n0.5\t8.1\t8.9\t3.1\t2.6\n1\t15.4\t14.6\t5.2\t5.9\n2\t26.1\t27.3\t10.7\t10.1\n5\t47.2\t45.8\t22.6\t23.5\n10\t63.9\t65.4\t38.2\t36.9\n20\t79.8\t78.1\t54.7\t56.3\n50\t92.6\t94.3\t76.9\t75.2\n100\t98.1\t96.7\t86.4\t88.0', opts: { mode: 'many' } },
    dose: { data: 'Dose (µM)\tCompound A\tCompound A\tCompound A\tCompound B\tCompound B\tCompound B\n0\t101.2\t98.4\t99.7\t100.8\t97.9\t102.1\n0.01\t99.1\t101.5\t97.2\t99.6\t102.3\t98.8\n0.03\t95.8\t97.4\t94.1\t100.4\t97.1\t99.9\n0.1\t84.2\t87.9\t82.6\t98.2\t95.7\t99.3\n0.3\t63.1\t59.8\t66.4\t91.5\t94.2\t89.8\n1\t33.5\t36.2\t31.1\t76.4\t79.9\t74.1\n3\t16.8\t14.2\t17.9\t51.2\t47.6\t53.8\n10\t8.1\t9.7\t6.9\t25.3\t22.1\t27.4\n30\t5.9\t4.6\t7.2\t12.4\t14.8\t10.9\n100\t5.2\t6.1\t4.3\t7.6\t9.1\t6.4', opts: { mode: 'many' } },
    stats: { data: 'Control\tLow dose\tHigh dose\n5.1\t5.9\t7.8\n4.8\t6.4\t8.3\n5.6\t5.5\t7.1\n5.3\t6.1\t8.9\n4.6\t6.8\t7.6\n5.2\t5.8\t8.1' }
  };

  /* ---------- options per tab ---------- */
  const MODE = { id: 'mode', label: 'The reading columns are', items: [['one', 'Repeats of one curve'], ['many', 'Separate curves, one per heading']] };
  const WEIGHT = { id: 'weight', label: 'Weighting', items: [['none', 'None (all points count equally)'], ['x1', '1 / concentration'], ['x2', '1 / concentration²'], ['y1', '1 / reading'], ['y2', '1 / reading²']] };
  const OPTIONS = {
    standard: [{ id: 'curve', label: 'Curve', items: [['line', 'Straight line'], ['origin', 'Straight line through zero'], ['quad', 'Quadratic (gentle bend)'], ['4pl', '4PL (S-shape, for ELISA)']] }, WEIGHT],
    kinetics: [{ id: 'model', label: 'Model', items: [['mm', 'Michaelis-Menten'], ['hill', 'Hill (cooperative enzyme)'], ['inhib', 'Substrate inhibition']] }, MODE,
      { id: 'enzyme', label: 'Enzyme concentration (optional, gives kcat)', number: true }],
    dose: [MODE, { id: 'scale', label: 'The doses are', items: [['plain', 'Plain concentrations'], ['log', 'Already log10 values']] },
      { pair: [{ id: 'bottom', label: 'Fix bottom at', number: true }, { id: 'top', label: 'Fix top at', number: true }] },
      { pair: [{ id: 'slope', label: 'Fix slope at', number: true }, { id: 'level', label: 'Dose giving reading', number: true }] }],
    stats: [{ id: 'test', label: 'Test', items: [['auto', 'Choose from the number of groups'], ['welch', 'Welch t test (2 separate groups)'], ['student', 'Student t test (equal spread assumed)'], ['paired', 'Paired t test (before and after)'], ['mw', 'Mann-Whitney (2 groups, uses ranks)'], ['one', 'One-sample t test (against a value)'], ['anova', 'One-way ANOVA with Tukey (2 or more)']] },
      { pair: [{ id: 'ga', label: 'First group', groups: true }, { id: 'gb', label: 'Second group', groups: true }] },
      { id: 'mu', label: 'Compare with this value', number: true }]
  };
  const HINTS = {
    standard: 'Paste from Excel. Known concentrations go in the first column and readings in the next ones. A heading row is fine.',
    kinetics: 'Paste from Excel. Substrate concentration goes in the first column and reaction rates in the next ones.',
    dose: 'Paste from Excel. Dose goes in the first column and responses in the next ones. Use 0 for the untreated control.',
    stats: 'Paste from Excel, with one column for each group and its name on top. Columns can have different lengths.'
  };
  const state = {};
  for (const t of Object.keys(OPTIONS)) state[t] = { data: '', samples: '', opts: {} };
  let tab = 'standard', current = null;

  function control(o) {
    if (o.pair) return `<div class="pair" id="pair-${o.pair[0].id}">${o.pair.map(control).join('')}</div>`;
    const v = state[tab].opts[o.id] ?? '';
    const field = o.number ? `<input id="o-${o.id}" inputmode="decimal" autocomplete="off" value="${esc(v)}">`
      : `<select id="o-${o.id}">${(o.items || []).map(([k, l]) => `<option value="${k}"${k === v ? ' selected' : ''}>${esc(l)}</option>`).join('')}</select>`;
    return `<div id="c-${o.id}"><label for="o-${o.id}">${esc(o.label)}</label>${field}</div>`;
  }
  const flat = () => OPTIONS[tab].flatMap(o => o.pair || [o]);
  const opt = id => state[tab].opts[id] ?? (flat().find(o => o.id === id)?.items?.[0][0] ?? '');
  function numOpt(id) {
    const t = String(opt(id)).trim();
    if (!t) return null;
    const v = P.number(t);
    if (!v) throw new Error(`"${t}" in the box "${flat().find(o => o.id === id).label}" is not a number.`);
    return v.value;
  }

  function show(name) {
    tab = name;
    document.querySelectorAll('#tabs button').forEach(b => { const on = b.id === `tab-${name}`; b.setAttribute('aria-selected', on); b.tabIndex = on ? 0 : -1; });
    $('work').setAttribute('aria-labelledby', `tab-${name}`);
    $('data').value = state[tab].data;
    $('samples').value = state[tab].samples;
    $('samplesBox').hidden = tab !== 'standard';
    $('dataHint').textContent = HINTS[tab];
    $('options').innerHTML = OPTIONS[tab].map(control).join('');
    run();
  }

  /* ---------- analyses: each returns {plot, notes, answer, blocks, methods} ---------- */

  const params = (names, fits, rows) => ({ head: ['', ...fits.flatMap(f => f.name ? [f.name, '95% CI'] : ['Best fit', '95% CI'])], rows: rows.map((r, i) => [names[i], ...r]) });
  const quality = fits => ({ title: 'How well it fits', head: ['', ...fits.map(f => f.name || 'Value')], rows: [
    ['R²', ...fits.map(f => fmt(f.r.r2))], ['Typical distance from the curve (Sy.x)', ...fits.map(f => fmt(f.r.syx))],
    ['Data points', ...fits.map(f => String(f.r.n))], ['Degrees of freedom', ...fits.map(f => String(f.r.df))]] });
  const who = f => f.name ? `${f.name}: ` : '';

  function readXY(mode) {
    const d = P.xy(state[tab].data, mode);
    if (mode === 'one' && tab !== 'standard') {
      const names = new Set(P.table(state[tab].data).headings.slice(1).map(h => h.replace(/[\s_#(.-]*(repeat|replicate|rep|r|n)?[\s_#.-]*\d*\)?$/i, '').toLowerCase()).filter(Boolean));
      if (names.size > 1) d.notes.push('Your columns have different names but are treated as repeats of one curve. If they are different samples, choose "Separate curves, one per heading" below.');
    }
    const pts = d.series.reduce((n, s) => n + s.x.length, 0);
    return { ...d, readAs: `Read ${pts} reading${pts === 1 ? '' : 's'}${d.series.length > 1 ? ` in ${d.series.length} curves` : ''}.` };
  }
  function checkSeries(d) {
    if (!d.series.length) throw new Error('No readings found. Put concentrations in the first column and at least one column of readings beside it.');
    if (d.series.length > 4) throw new Error(`There are ${d.series.length} separate curves. Halfmax shows up to 4 at once. If the columns are repeats, give them the same heading or choose "Repeats of one curve".`);
  }

  function standard(d) {
    const s = d.series[0], kind = opt('curve'), wt = opt('weight');
    if (s.x.some(v => v < 0)) throw new Error('Concentrations cannot be negative.');
    let w = null;
    if (wt !== 'none') {
      const base = wt[0] === 'x' ? s.x : s.y;
      if (base.some(v => v <= 0)) throw new Error(wt[0] === 'x' ? 'This weighting divides by the concentration, so it cannot be used with a zero standard. Choose another weighting or leave out the zero standard.' : 'This weighting divides by the reading, so every reading must be above zero.');
      w = base.map(v => wt[1] === '1' ? 1 / v : 1 / v ** 2);
    }
    const r = kind === '4pl' ? S.fitLogistic4(s.x, s.y, { w }) : S.fitLinear(kind, s.x, s.y, { w });
    const notes = [], lo = Math.min(...s.x), hi = Math.max(...s.x), names = { line: ['Intercept', 'Slope'], origin: ['Slope'], quad: ['Constant', 'x term', 'x² term'], '4pl': ['Bottom', 'Top', 'Midpoint concentration', 'Slope factor'] }[kind];
    const val = i => kind === '4pl' && i === 2 ? 10 ** r.params[i] : r.params[i];
    const ci = i => kind === '4pl' && i === 2 ? r.ci[i].map(v => 10 ** v) : r.ci[i];
    if (!r.determined) notes.push('The points do not pin down every value of this curve. Use more concentrations or a simpler curve.');
    const slopeIndex = kind === 'line' ? 1 : 0;
    if ((kind === 'line' || kind === 'origin') && r.ci[slopeIndex][0] <= 0 && r.ci[slopeIndex][1] >= 0) notes.push('The slope is not clearly different from zero, so this curve cannot be used to read concentrations.');
    const back = v => S.backCalculate(kind, r.params, v, lo, hi);
    const said = { ok: 'Within the standards', below: 'Below the lowest standard', above: 'Above the highest standard', none: 'Outside the range of the curve', ambiguous: 'Fits two concentrations' };

    const smp = P.samples(state[tab].samples), at = [], rows = [];
    let outside = false;
    for (const q of smp.samples) {
      const m = S.mean(q.readings), b = back(m), row = [q.name, fmt(m), fmt(b.x), fmt(q.dilution), fmt(b.x * q.dilution)];
      if (kind === 'line' && !w) row.push(isFinite(b.x) ? range(S.linearInverseCI(r, s.x, b.x, q.readings.length).map(v => v * q.dilution)) : 'not available');
      rows.push([...row, said[b.status]]);
      if (b.status !== 'ok') outside = true;
      if (isFinite(b.x) && b.x >= 0) at.push({ x: b.x, y: m, name: q.name });
    }
    if (outside) notes.push('Some samples fall outside your standards. Those concentrations are guesses beyond the curve. Dilute or concentrate the sample and measure it again.');
    const blocks = [];
    if (rows.length) blocks.push({ title: 'Your samples', head: ['Sample', 'Mean reading', 'Read from curve', 'Dilution', 'Original concentration', ...(kind === 'line' && !w ? ['95% CI'] : []), 'Check'], rows, foot: kind === 'line' && !w ? 'The CI covers scatter in the readings and in the curve. It does not include pipetting or dilution errors.' : '' });
    blocks.push({ title: 'The curve', ...params(names, [{ name: '' }], r.params.map((_, i) => [fmt(val(i)), range(ci(i))])) });
    blocks.push({ title: 'Standards read back from the curve', head: ['Known', 'Mean reading', 'Read back', 'Recovery'], rows: S.uniq(s.x).map(x => {
      const m = S.mean(s.y.filter((_, i) => s.x[i] === x)), b = back(m);
      return [fmt(x), fmt(m), fmt(b.x), x > 0 && isFinite(b.x) ? `${fmt(100 * b.x / x, 3)}%` : '\u2013'];
    }), foot: 'Recovery near 100% means the curve describes that standard well. Labs often accept 80 to 120%, but follow the limits of your own assay.' });
    const q = quality([{ name: '', r }]);
    if ((kind === 'line' || kind === 'origin') && !w) {
      const b = Math.abs(r.params[slopeIndex]);
      q.rows.push(['Detection limit (3.3 × Sy.x / slope)', fmt(3.3 * r.syx / b)], ['Quantification limit (10 × Sy.x / slope)', fmt(10 * r.syx / b)]);
    }
    blocks.push(q);
    const cname = { line: 'a straight line', origin: 'a straight line through the origin', quad: 'a quadratic curve', '4pl': 'a four-parameter logistic curve' }[kind];
    return { notes: [...smp.notes, ...notes], blocks, plot: { log: kind === '4pl', series: [{ name: 'Standards', x: s.x, y: s.y, curve: r.predict, at }], xLabel: d.xName || 'Concentration', yLabel: 'Reading', title: 'Standard curve' },
      methods: `Standards were fitted with ${cname} by ${w ? 'weighted ' : ''}least squares${w ? ` (weight ${wt[0] === 'x' ? '1/concentration' : '1/reading'}${wt[1] === '2' ? '²' : ''})` : ''} using Halfmax (R² = ${fmt(r.r2)}, n = ${r.n} readings). Sample concentrations were read from the mean of each sample's readings and multiplied by the dilution factor.` };
  }

  function kinetics(d) {
    const model = opt('model'), E = numOpt('enzyme'), names = S.kinetics[model].names, notes = [];
    if (E !== null && !(E > 0)) throw new Error('The enzyme concentration must be above zero.');
    const label = { mm: 'Michaelis-Menten', hill: 'Hill', inhib: 'substrate inhibition' };
    const fits = d.series.map(s => {
      try { return { name: s.name, s, r: S.fitKinetics(model, s.x, s.y) }; } catch (e) { throw new Error(who(s) + e.message); }
    });
    for (const f of fits) {
      const hi = Math.max(...f.s.x), [, K] = f.r.params;
      if (!f.r.determined) notes.push(`${who(f)}the points do not pin down every value of this model. Try the simpler Michaelis-Menten model or add more substrate concentrations.`);
      else if (f.r.ci.some(c => c[0] <= 0)) notes.push(`${who(f)}at least one value is very uncertain (its 95% CI reaches zero).`);
      if (hi < 2 * K) notes.push(`${who(f)}the highest substrate concentration is below twice ${names[1]}, so Vmax is a guess beyond your data. Add higher concentrations.`);
      if (Math.min(...f.s.x.filter(v => v > 0)) > K) notes.push(`${who(f)}every substrate concentration is above ${names[1]}, so ${names[1]} is poorly supported. Add lower concentrations.`);
      if (model === 'inhib' && f.r.params[2] > hi) notes.push(`${who(f)}Ki is above your highest concentration, so there is little sign of substrate inhibition in these points.`);
    }
    const rows = names.map((_, i) => fits.flatMap(f => [fmt(f.r.params[i]), range(f.r.ci[i])])), rowNames = [...names];
    if (E !== null) {
      rowNames.push('kcat (Vmax / enzyme)');
      rows.push(fits.flatMap(f => [fmt(f.r.params[0] / E), range(f.r.ci[0].map(v => v / E))]));
      if (model !== 'hill') { rowNames.push('kcat / Km'); rows.push(fits.flatMap(f => [fmt(f.r.params[0] / E / f.r.params[1]), '\u2013'])); }
    }
    const blocks = [{ title: 'Kinetic constants', ...params(rowNames, fits, rows), foot: E !== null ? 'kcat is only right if the rate and the enzyme use the same concentration unit, for example µM per second and µM.' : 'Vmax has the unit of your rates. Km, K0.5 and Ki have the unit of your substrate.' }];
    const cmp = Object.keys(S.kinetics).map(m => [label[m][0].toUpperCase() + label[m].slice(1), ...fits.map(f => { try { const r = S.fitKinetics(m, f.s.x, f.s.y); return r.determined ? fmt(r.aicc, 4) : 'not available'; } catch { return 'does not fit'; } })]);
    blocks.push({ title: 'Which model suits the data? (AICc)', head: ['Model', ...fits.map(f => f.name || 'AICc')], rows: cmp, foot: 'Lower is better. A gap below about 2 is too small to matter, so then prefer Michaelis-Menten, the simplest one. Compare only within one column.' });
    blocks.push(quality(fits));
    return { notes, blocks, plot: { series: fits.map(f => ({ ...f.s, curve: f.r.predict })), xLabel: d.xName || 'Substrate concentration', yLabel: 'Reaction rate', title: 'Enzyme kinetics' },
      methods: `Initial rates were fitted directly to the ${label[model]} equation by nonlinear least squares using Halfmax. ${fits.map(f => `${who(f)}${names.map((n, i) => `${n} = ${fmt(f.r.params[i])} (95% CI ${range(f.r.ci[i])})`).join(', ')}`).join('; ')}.` };
  }

  function dose(d) {
    const fixed = {}, notes = [], level = numOpt('level');
    [['bottom', 0], ['top', 1], ['slope', 3]].forEach(([k, i]) => { const v = numOpt(k); if (v !== null) fixed[i] = v; });
    if (fixed[3] === 0) throw new Error('The slope cannot be fixed at zero.');
    if (0 in fixed && 1 in fixed && fixed[0] >= fixed[1]) throw new Error('The fixed bottom must be lower than the fixed top.');
    const isLog = opt('scale') === 'log';
    const fits = d.series.map(s => {
      const x = isLog ? s.x.map(v => 10 ** v) : s.x;
      try { return { name: s.name, s: { ...s, x }, r: S.fitLogistic4(x, s.y, { fixed }) }; } catch (e) { throw new Error(who(s) + e.message); }
    });
    const falling = fits.map(f => (f.r.params[1] - f.r.params[0]) * f.r.params[3] < 0);
    const mid = falling.every(Boolean) ? 'IC50' : falling.some(Boolean) ? 'IC50 / EC50' : 'EC50';
    for (const f of fits) {
      const [b, t, c] = f.r.params, pos = f.s.x.filter(v => v > 0), lo = Math.min(...pos), hi = Math.max(...pos), C = 10 ** c, span = Math.abs(t - b);
      if (b > t) notes.push(`${who(f)}the fitted bottom is above the top. Check the fixed values.`);
      if (!f.r.determined) notes.push(`${who(f)}the points do not pin down every value of this curve, so do not report this ${mid}.`);
      if (C < lo || C > hi) notes.push(`${who(f)}the ${mid} is outside the doses you tested, so it is a guess beyond your data.`);
      const end = f.r.params[3] > 0 ? t : b, start = f.r.params[3] > 0 ? b : t;
      const endFixed = (f.r.params[3] > 0 ? 1 : 0) in fixed, startFixed = (f.r.params[3] > 0 ? 0 : 1) in fixed;
      if (!endFixed && Math.abs(f.r.predict(hi) - end) > 0.15 * span) notes.push(`${who(f)}the curve has not levelled off at the highest dose. The ${mid} depends on a plateau you have not measured. Add higher doses, or fix that plateau if you know it.`);
      if (!startFixed && !f.s.x.includes(0) && Math.abs(f.r.predict(lo) - start) > 0.15 * span) notes.push(`${who(f)}the curve has not levelled off at the lowest dose. Add lower doses or an untreated control.`);
      if (f.r.determined && f.r.ci[2][1] - f.r.ci[2][0] > 1) notes.push(`${who(f)}the ${mid} is very uncertain: its 95% CI spans more than a factor of 10.`);
    }
    const cell = (f, i, g = v => v) => i in fixed ? [fmt(g(f.r.params[i])), 'fixed'] : [fmt(g(f.r.params[i])), range(f.r.ci[i].map(g))];
    const names = [mid, `log10 ${mid}`, 'Slope (Hill)', 'Bottom', 'Top'];
    const rows = [fits.flatMap(f => cell(f, 2, v => 10 ** v)), ...[2, 3, 0, 1].map(i => fits.flatMap(f => cell(f, i)))];
    if (level !== null) { names.push(`Dose giving a reading of ${fmt(level)}`); rows.push(fits.flatMap(f => { const v = S.invertLogistic4(f.r.params, level); return [isFinite(v) ? fmt(v) : 'never reached', '\u2013']; })); }
    const blocks = [{ title: 'Dose-response values', ...params(names, fits, rows), foot: `This ${mid} is the dose halfway between the fitted bottom and top (relative ${mid}). For the dose where the reading is exactly 50, type 50 in "Dose giving reading".` }, quality(fits)];
    return { notes, blocks, plot: { log: true, series: fits.map(f => ({ ...f.s, curve: f.r.predict })), xLabel: isLog ? 'Dose (converted back from log10)' : d.xName || 'Dose', yLabel: 'Response', title: 'Dose-response curve' },
      methods: `Dose-response data were fitted to a four-parameter logistic curve by nonlinear least squares using Halfmax${Object.keys(fixed).length ? ` (${Object.entries(fixed).map(([i, v]) => `${['bottom', 'top', '', 'slope'][i]} fixed at ${fmt(v)}`).join(', ')})` : ''}. ${fits.map(f => `${who(f)}${mid} = ${fmt(10 ** f.r.params[2])} (95% CI ${range(f.r.ci[2].map(v => 10 ** v))}), Hill slope = ${fmt(f.r.params[3])}`).join('; ')}.` };
  }

  function stats(d) {
    let test = opt('test');
    const gs = d.groups, notes = [];
    if (!gs.length) throw new Error('No numbers found. Put each group in its own column.');
    if (test === 'auto') test = gs.length === 1 ? 'one' : gs.length === 2 ? 'welch' : 'anova';
    const two = ['welch', 'student', 'paired', 'mw'].includes(test);
    if (two && gs.length < 2) throw new Error('This test compares two groups, but there is only one column of numbers.');
    let use = gs, answer, blocks = [], methods;
    const pick = id => gs[Math.min(gs.length - 1, Number(opt(id) || (id === 'gb' ? 1 : 0)))];
    if (two) { use = [pick('ga'), pick('gb')]; if (use[0] === use[1]) throw new Error('Choose two different groups.'); }
    if (test === 'one') use = [pick('ga')];
    const meaning = 'If there were really no difference, a gap at least this large would turn up with that probability.';
    if (test === 'anova') {
      const r = S.anova(use.map(g => g.values)), tk = S.tukey(use.map(g => g.values));
      const sds = use.map(g => S.sd(g.values));
      if (Math.max(...sds) > 2 * Math.min(...sds)) notes.push('The spread differs a lot between groups (more than twofold). ANOVA assumes similar spread, so treat this result with care.');
      answer = `One-way ANOVA: F(${r.df1}, ${r.df2}) = ${fmt(r.F)}, ${pEq(r.p)}. ${r.p < 0.05 ? 'At least one group mean differs from the others at the 5% level.' : 'No clear difference between the group means at the 5% level. This does not prove they are equal.'}`;
      blocks.push({ title: 'Which groups differ? (Tukey)', head: ['Pair', 'Difference', '95% CI', 'Adjusted p'], rows: tk.map(t => [`${use[t.i].name} \u2212 ${use[t.j].name}`, fmt(t.diff), range(t.ci), pText(t.p)]), foot: 'These p values and intervals are already corrected for making several comparisons.' });
      methods = `Groups were compared by one-way ANOVA (F(${r.df1}, ${r.df2}) = ${fmt(r.F)}, ${pEq(r.p)}) followed by Tukey's HSD test using Halfmax.`;
    } else if (test === 'mw') {
      const [a, b] = use, r = S.mannWhitney(a.values, b.values);
      answer = `Mann-Whitney: U = ${fmt(r.U)}, ${pEq(r.p)}. ${r.p < 0.05 ? 'Values in one group tend to be higher than in the other at the 5% level.' : 'No clear difference at the 5% level. This does not prove the groups are equal.'}`;
      if (Math.min(a.values.length, b.values.length) < 4) notes.push('With fewer than 4 values in a group, this test often cannot reach p < 0.05 even when the groups differ.');
      methods = `${a.name} and ${b.name} were compared with a two-sided Mann-Whitney test (${r.exact ? 'exact' : 'normal approximation with tie and continuity corrections'}) using Halfmax (U = ${fmt(r.U)}, ${pEq(r.p)}).`;
    } else {
      let r, what, name;
      if (test === 'one') {
        const mu = numOpt('mu') ?? 0;
        r = S.tOneSample(use[0].values, mu); what = `${use[0].name} differs from ${fmt(mu)} by`; name = 'One-sample t test';
      } else {
        const [a, b] = use;
        what = `${a.name} minus ${b.name} is`;
        if (test === 'paired') {
          const rows = a.column.map((v, i) => [v, b.column[i]]), pairs = rows.filter(q => q[0] !== null && q[1] !== null), lost = rows.filter(q => (q[0] === null) !== (q[1] === null)).length;
          if (lost) notes.push(`${lost} row${lost > 1 ? 's' : ''} without a partner ${lost > 1 ? 'were' : 'was'} left out of the paired test.`);
          use = [{ ...a, values: pairs.map(q => q[0]) }, { ...b, values: pairs.map(q => q[1]) }];
          r = S.tPaired(use[0].values, use[1].values); name = 'Paired t test';
        } else { r = test === 'student' ? S.tStudent(a.values, b.values) : S.tWelch(a.values, b.values); name = test === 'student' ? 'Student t test' : 'Welch t test'; }
      }
      answer = `${what} ${fmt(r.diff)} (95% CI ${range(r.ci)}), ${pEq(r.p)}. ${meaning}`;
      blocks.push({ title: name, head: ['', 'Value'], rows: [['Difference', fmt(r.diff)], ['95% CI of the difference', range(r.ci)], ['t', fmt(r.t)], ['Degrees of freedom', fmt(r.df)], ['p (two-sided)', pText(r.p)], ["Effect size (Cohen's d)", fmt(r.d, 3)]] });
      methods = `${test === 'one' ? `${use[0].name} was compared with ${fmt(numOpt('mu') ?? 0)}` : `${use[0].name} and ${use[1].name} were compared`} with a two-sided ${name.replace(/^(One|Paired)/, m => m.toLowerCase())} using Halfmax (t(${fmt(r.df)}) = ${fmt(r.t)}, ${pEq(r.p)}, difference ${fmt(r.diff)}, 95% CI ${range(r.ci)}).`;
    }
    const ds = use.map(g => ({ ...g, ...S.describe(g.values) }));
    blocks.push({ title: 'Each group', head: ['Group', 'n', 'Mean', 'SD', 'SEM', '95% CI of the mean', 'Median'], rows: ds.map(g => [g.name, String(g.n), fmt(g.mean), fmt(g.sd), fmt(g.sem), range(g.ci), fmt(g.median)]), foot: 'n should count independent samples. Repeated readings of the same sample are not independent, so average those first.' });
    return { notes, answer, blocks, methods, plot: { strips: true, groups: ds, yLabel: 'Value', title: 'Groups with mean and 95% CI' }, two, test };
  }

  /* ---------- run and draw ---------- */

  function syncStats(d) {
    const pickers = ['ga', 'gb'];
    pickers.forEach((id, k) => {
      const el = $(`o-${id}`), v = Math.min(Number(state.stats.opts[id] ?? k), Math.max(0, d.groups.length - 1));
      el.innerHTML = d.groups.map((g, i) => `<option value="${i}"${i === v ? ' selected' : ''}>${esc(g.name)}</option>`).join('');
    });
    let test = opt('test');
    if (test === 'auto') test = d.groups.length === 1 ? 'one' : d.groups.length === 2 ? 'welch' : 'anova';
    $('pair-ga').hidden = test === 'anova' || d.groups.length < 2;
    $('c-gb').hidden = test === 'one';
    $('c-mu').hidden = test !== 'one';
  }

  const table = b => `<div class="block"><h2>${esc(b.title)}</h2><div class="scroll"><table><thead><tr>${b.head.map(h => `<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${b.rows.map(r => `<tr>${r.map((c, i) => i ? `<td>${esc(c)}</td>` : `<th scope="row">${esc(c)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>${b.foot ? `<p>${esc(b.foot)}</p>` : ''}</div>`;

  function run() {
    current = null;
    const msg = $('message');
    msg.hidden = true; $('results').hidden = true; $('readAs').textContent = '';
    const empty = !state[tab].data.trim();
    try {
      let d, r;
      if (tab === 'stats') {
        d = P.groups(state[tab].data);
        syncStats(d);
        if (!empty) $('readAs').textContent = [`Read ${d.groups.length} group${d.groups.length === 1 ? '' : 's'} (n = ${d.groups.map(g => g.values.length).join(', ')}).`, ...d.notes].join(' ');
      } else if (!empty) {
        d = readXY(tab === 'standard' ? 'one' : opt('mode'));
        $('readAs').textContent = [d.readAs, ...d.notes].join(' ');
      }
      if (empty) { msg.className = 'message info'; msg.textContent = 'Paste your data, or load the example (made-up numbers) to see how it works.'; msg.hidden = false; return; }
      if (tab === 'stats') r = stats(d);
      else { checkSeries(d); r = { standard, kinetics, dose }[tab](d); }
      current = r;
      $('notes').innerHTML = (r.answer ? `<p class="answer">${esc(r.answer)}</p>` : '') + r.notes.map(n => `<p class="note">${esc(n[0].toUpperCase() + n.slice(1))}</p>`).join('');
      $('tables').innerHTML = r.blocks.map(table).join('');
      $('methods').textContent = r.methods;
      $('results').hidden = false;
      draw();
    } catch (e) {
      msg.className = 'message'; msg.textContent = e.message; msg.hidden = false; $('results').hidden = true;
    }
  }

  const dark = window.matchMedia('(prefers-color-scheme: dark)');
  let drawn = null;
  const render = (W, H, theme) => (current.plot.strips ? G.strips : G.curves)(current.plot, W, H, theme);
  function draw() {
    if (!current) return;
    const W = Math.max(280, Math.floor($('plot').clientWidth)), H = Math.round(Math.min(440, Math.max(300, W * 0.6)));
    drawn = render(W, H, dark.matches ? 'dark' : 'light');
    $('plot').innerHTML = drawn.svg;
    $('tip').hidden = true;
  }

  function save(name, blob) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 10000);
  }
  const csvCell = c => /[",\n]/.test(c) ? `"${c.replace(/"/g, '""')}"` : c;

  /* ---------- events ---------- */
  $('tabs').addEventListener('click', e => { const b = e.target.closest('button'); if (b) location.hash = b.id.slice(4); });
  $('tabs').addEventListener('keydown', e => {
    const all = [...document.querySelectorAll('#tabs button')], i = all.indexOf(document.activeElement);
    const to = { ArrowRight: i + 1, ArrowLeft: i - 1, Home: 0, End: all.length - 1 }[e.key];
    if (to === undefined || i < 0) return;
    e.preventDefault();
    const b = all[(to + all.length) % all.length]; b.focus(); location.hash = b.id.slice(4);
  });
  const fromHash = () => show(OPTIONS[location.hash.slice(1)] ? location.hash.slice(1) : 'standard');
  window.addEventListener('hashchange', fromHash);
  $('data').addEventListener('input', () => { state[tab].data = $('data').value; if (tab === 'stats') { delete state.stats.opts.ga; delete state.stats.opts.gb; } run(); });
  $('samples').addEventListener('input', () => { state[tab].samples = $('samples').value; run(); });
  $('options').addEventListener('input', e => { state[tab].opts[e.target.id.slice(2)] = e.target.value; run(); });
  $('example').addEventListener('click', () => {
    Object.assign(state[tab], { data: EXAMPLES[tab].data, samples: EXAMPLES[tab].samples || '', opts: { ...EXAMPLES[tab].opts } });
    show(tab);
  });
  $('clear').addEventListener('click', () => { Object.assign(state[tab], { data: '', samples: '', opts: {} }); show(tab); $('data').focus(); });
  $('saveSvg').addEventListener('click', () => save(`halfmax-${tab}.svg`, new Blob([render(760, 460, 'light').svg], { type: 'image/svg+xml' })));
  $('savePng').addEventListener('click', () => {
    const img = new Image(), url = URL.createObjectURL(new Blob([render(760, 460, 'light').svg], { type: 'image/svg+xml' }));
    img.onload = () => {
      const c = document.createElement('canvas'); c.width = 2280; c.height = 1380;
      c.getContext('2d').drawImage(img, 0, 0, c.width, c.height);
      URL.revokeObjectURL(url);
      c.toBlob(b => save(`halfmax-${tab}.png`, b), 'image/png');
    };
    img.src = url;
  });
  $('saveCsv').addEventListener('click', () => {
    const out = current.blocks.flatMap(b => [[b.title], b.head, ...b.rows, []]).map(r => r.map(c => csvCell(String(c).replace(/^\u2212/, '-').replace(/ \u2212(?=\d)/g, ' -').replace(/e\u2212/g, 'e-'))).join(','));
    save(`halfmax-${tab}.csv`, new Blob(['\ufeff' + out.join('\r\n')], { type: 'text/csv' }));
  });
  $('copy').addEventListener('click', async () => {
    const b = $('copy');
    try { await navigator.clipboard.writeText($('methods').textContent); b.textContent = 'Copied'; } catch { getSelection().selectAllChildren($('methods')); b.textContent = 'Selected, press Ctrl+C'; }
    setTimeout(() => { b.textContent = 'Copy'; }, 2000);
  });
  $('plot').addEventListener('pointermove', e => {
    if (!drawn) return;
    const box = $('plot').getBoundingClientRect(), x = e.clientX - box.left, y = e.clientY - box.top, tip = $('tip');
    let best = null, near = 24;
    for (const m of drawn.marks) { const q = Math.hypot(m.px - x, m.py - y); if (q < near) { near = q; best = m; } }
    tip.hidden = !best;
    if (best) {
      tip.textContent = `${best.label ? best.label + ': ' : ''}${best.x === undefined ? '' : fmt(best.x) + ', '}${fmt(best.y)}`;
      tip.style.left = `${Math.min(box.width - 70, Math.max(70, best.px))}px`; tip.style.top = `${best.py}px`;
    }
  });
  $('plot').addEventListener('pointerleave', () => { $('tip').hidden = true; });
  dark.addEventListener('change', draw);
  let width = 0;
  new ResizeObserver(([en]) => { const w = Math.floor(en.contentRect.width); if (w !== width) { width = w; draw(); } }).observe($('plot'));
  fromHash();
})();
