// Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
// Small SVG charts. Colours are written as attributes so a saved figure looks the same anywhere.
(function (root) {
  'use strict';
  const THEMES = {
    light: { surface: '#fffdf8', text: '#1f2430', mute: '#545866', grid: '#e8e0d1', axis: '#a89d8a', series: ['#2a63b0', '#c4511a', '#0e8a72', '#8a4fb0'] },
    dark: { surface: '#25221e', text: '#efe8da', mute: '#bdb4a4', grid: '#38342d', axis: '#7d7566', series: ['#5b93e0', '#d9733a', '#1f9c82', '#a974d6'] }
  };
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const FONT = "'DM Sans', Arial, sans-serif";

  function niceTicks(lo, hi, count) {
    if (!(hi > lo)) { const pad = Math.abs(lo) * 0.1 || 1; lo -= pad; hi += pad; }
    const raw = (hi - lo) / count, mag = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= raw * 0.999);
    const a = Math.floor(lo / step + 1e-9), b = Math.ceil(hi / step - 1e-9), out = [];
    for (let i = a; i <= b; i++) out.push(+(i * step).toPrecision(12));
    return out;
  }
  function tickLabel(v) {
    const a = Math.abs(v);
    if (a !== 0 && (a < 1e-3 || a >= 1e6)) return v.toExponential().replace('e+', 'e');
    return String(+v.toPrecision(10));
  }

  const SHAPES = [
    (x, y) => `<circle cx="${x}" cy="${y}" r="4.5"`,
    (x, y) => `<rect x="${x - 4.2}" y="${y - 4.2}" width="8.4" height="8.4"`,
    (x, y) => `<path d="M${x} ${y - 5.6}L${x + 5.2} ${y + 3.8}H${x - 5.2}Z"`,
    (x, y) => `<path d="M${x} ${y - 6}L${x + 6} ${y}L${x} ${y + 6}L${x - 6} ${y}Z"`
  ];

  function frame(o, W, H, T, yt, sy, L, R, top, bottom) {
    let s = '';
    for (const v of yt) s += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="${T.grid}"/><text x="${L - 8}" y="${sy(v) + 4}" text-anchor="end" fill="${T.mute}">${esc(tickLabel(v))}</text>`;
    s += `<line x1="${L}" x2="${W - R}" y1="${H - bottom}" y2="${H - bottom}" stroke="${T.axis}"/>`;
    s += `<text x="${(L + W - R) / 2}" y="${H - 10}" text-anchor="middle" fill="${T.text}" font-weight="600">${esc(o.xLabel || '')}</text>`;
    s += `<text transform="translate(16 ${(top + H - bottom) / 2}) rotate(-90)" text-anchor="middle" fill="${T.text}" font-weight="600">${esc(o.yLabel || '')}</text>`;
    return s;
  }
  const wrap = (W, H, T, label, body) => `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="${esc(label)}" font-family="${FONT}" font-size="13"><rect width="${W}" height="${H}" fill="${T.surface}"/>${body}</svg>`;

  // Legend rows that wrap to the available width. Returns {svg, height}.
  function legend(items, L, maxW, T) {
    if (items.length < 2) return { svg: '', height: 0 };
    let x = L, y = 18, s = '';
    items.forEach((it, i) => {
      const name = it.name.length > 28 ? it.name.slice(0, 27) + '…' : it.name, w = 36 + name.length * 7.4;
      if (x > L && x + w > maxW) { x = L; y += 20; }
      s += `${SHAPES[it.shape](x + 6, y - 4)} fill="${it.color}"/><text x="${x + 17}" y="${y}" fill="${T.text}">${esc(name)}</text>`;
      x += w;
    });
    return { svg: s, height: y + 8 };
  }

  // o: {log, series:[{name,x,y,curve,at:[{x,y,name}]}], xLabel, yLabel}
  function curves(o, W, H, theme) {
    const T = THEMES[theme], L = 66, R = 18, bottom = 52;
    const xs = o.series.flatMap(s => [...s.x, ...(s.at || []).map(a => a.x)]).filter(isFinite);
    const positive = xs.filter(v => v > 0), log = o.log && positive.length > 0;
    const leg = legend([...o.series.map((s, i) => ({ name: s.name || 'Data', color: T.series[i], shape: i })),
      ...(o.series.some(s => (s.at || []).length) ? [{ name: 'Your samples', color: T.series[1], shape: 3 }] : [])], L, W - R, T);
    const top = 16 + leg.height;
    let sx, xt, x0, x1, zeroAt = null;
    if (log) {
      let a = Math.floor(Math.log10(Math.min(...positive)) + 1e-9), b = Math.ceil(Math.log10(Math.max(...positive)) - 1e-9);
      if (a === b) b++;
      const hasZero = xs.some(v => v === 0), from = hasZero ? a - 1 : a;
      sx = v => L + 10 + ((v === 0 ? from : Math.log10(v)) - from) / (b - from) * (W - R - L - 20);
      const every = Math.max(1, Math.ceil((b - a + 1) / Math.max(3, Math.floor((W - L - R) / 62))));
      xt = []; for (let e = a; e <= b; e += every) xt.push(10 ** e);
      if (hasZero) zeroAt = sx(0);
      x0 = a; x1 = b;
    } else {
      xt = niceTicks(Math.min(0, ...xs), Math.max(...xs), W < 480 ? 4 : 7);
      x0 = xt[0]; x1 = xt[xt.length - 1];
      sx = v => L + 10 + (v - x0) / (x1 - x0) * (W - R - L - 20);
    }
    const lines = o.series.map(s => {
      if (!s.curve) return [];
      const N = 240, pts = [];
      for (let i = 0; i <= N; i++) {
        const v = log ? 10 ** (x0 + (x1 - x0) * i / N) : x0 + (x1 - x0) * i / N;
        if (!log && v < 0) continue;
        const y = s.curve(v);
        if (isFinite(y)) pts.push([v, y]);
      }
      return pts;
    });
    const ys = o.series.flatMap(s => [...s.y, ...(s.at || []).map(a => a.y)]);
    const dLo = Math.min(...ys), dHi = Math.max(...ys), span = dHi - dLo || 1;
    // let the curve extend the axis a little, but never squash the data
    const cy = lines.flat().map(p => p[1]).filter(v => v > dLo - 0.35 * span && v < dHi + 0.35 * span);
    const yt = niceTicks(Math.min(dLo >= 0 && dLo < 0.35 * dHi ? 0 : dLo, ...cy), Math.max(dHi, ...cy), 6);
    const y0 = yt[0], y1 = yt[yt.length - 1], sy = v => H - bottom - (v - y0) / (y1 - y0) * (H - bottom - top);
    let s = leg.svg + frame(o, W, H, T, yt, sy, L, R, top, bottom);
    for (const v of xt) s += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${H - bottom}" y2="${H - bottom + 5}" stroke="${T.axis}"/><text x="${sx(v)}" y="${H - bottom + 19}" text-anchor="middle" fill="${T.mute}">${esc(tickLabel(+v.toPrecision(12)))}</text>`;
    if (zeroAt !== null) {
      const g = (zeroAt + sx(10 ** x0)) / 2, y = H - bottom;
      s += `<text x="${zeroAt}" y="${y + 19}" text-anchor="middle" fill="${T.mute}">0</text><rect x="${g - 4}" y="${y - 2}" width="8" height="4" fill="${T.surface}"/><path d="M${g - 7} ${y + 5}l6 -10M${g + 1} ${y + 5}l6 -10" stroke="${T.axis}" fill="none"/>`;
    }
    const marks = [];
    o.series.forEach((r, i) => {
      let d = '', pen = false;
      for (const [vx, vy] of lines[i]) {
        const inside = vy >= y0 && vy <= y1;
        if (inside) d += `${pen ? 'L' : 'M'}${sx(vx).toFixed(2)} ${sy(vy).toFixed(2)}`;
        pen = inside;
      }
      if (d) s += `<path d="${d}" fill="none" stroke="${T.series[i]}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>`;
    });
    o.series.forEach((r, i) => {
      r.x.forEach((v, j) => {
        s += `${SHAPES[i](+sx(v).toFixed(2), +sy(r.y[j]).toFixed(2))} fill="${T.series[i]}" stroke="${T.surface}" stroke-width="1.5"/>`;
        marks.push({ px: sx(v), py: sy(r.y[j]), label: r.name, x: v, y: r.y[j] });
      });
      for (const a of r.at || []) if (isFinite(a.x) && !(log && a.x < 0)) {
        s += `${SHAPES[3](+sx(a.x).toFixed(2), +sy(a.y).toFixed(2))} fill="${T.series[1]}" stroke="${T.surface}" stroke-width="1.5"/>`;
        marks.push({ px: sx(a.x), py: sy(a.y), label: a.name, x: a.x, y: a.y });
      }
    });
    return { svg: wrap(W, H, T, o.title, s), marks, W, H };
  }

  // o: {groups:[{name, values, mean, ci}], yLabel}
  function strips(o, W, H, theme) {
    const T = THEMES[theme], L = 66, R = 18, bottom = 52, top = 18, n = o.groups.length;
    const all = o.groups.flatMap(g => [...g.values, ...g.ci.filter(isFinite)]);
    const lo = Math.min(...all), hi = Math.max(...all);
    const yt = niceTicks(lo >= 0 && lo < 0.5 * hi ? 0 : lo, hi, 6), y0 = yt[0], y1 = yt[yt.length - 1];
    const sy = v => H - bottom - (v - y0) / (y1 - y0) * (H - bottom - top);
    const band = (W - L - R) / n, marks = [];
    let s = frame(o, W, H, T, yt, sy, L, R, top, bottom);
    o.groups.forEach((g, i) => {
      const cx = L + band * (i + 0.5), spread = Math.min(26, band * 0.22), chars = Math.max(3, Math.floor(band / 7.6));
      const name = g.name.length > chars ? g.name.slice(0, chars - 1) + '…' : g.name;
      s += `<text x="${cx}" y="${H - bottom + 19}" text-anchor="middle" fill="${T.text}">${esc(name)}</text>`;
      g.values.forEach((v, j) => {
        const px = cx - spread * 0.7 + spread * (((j * 0.618034) % 1) * 2 - 1) * 0.6, py = sy(v);
        s += `<circle cx="${px.toFixed(2)}" cy="${py.toFixed(2)}" r="4.5" fill="${T.series[0]}" stroke="${T.surface}" stroke-width="1.5"/>`;
        marks.push({ px, py, label: g.name, y: v });
      });
      const mx = cx + spread * 0.9;
      if (g.ci.every(isFinite)) s += `<path d="M${mx} ${sy(g.ci[0])}V${sy(g.ci[1])}M${mx - 6} ${sy(g.ci[0])}h12M${mx - 6} ${sy(g.ci[1])}h12" stroke="${T.text}" stroke-width="2" fill="none"/>`;
      s += `<path d="M${mx - 11} ${sy(g.mean)}h22" stroke="${T.text}" stroke-width="3"/>`;
      marks.push({ px: mx, py: sy(g.mean), label: `${g.name}, mean`, y: g.mean });
    });
    return { svg: wrap(W, H, T, o.title, s), marks, W, H };
  }

  root.BioPlot = { curves, strips, esc };
})(self);
