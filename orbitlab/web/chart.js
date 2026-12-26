// Small charts.  The curves are drawn once; only the time cursor is redrawn while playing.
export const fmt = (x, d = 0) => x == null || !isFinite(x) ? '–' : x.toLocaleString('en', { minimumFractionDigits: d, maximumFractionDigits: d });
const FONT = '12px -apple-system,"Segoe UI",Roboto,Arial,sans-serif', DIM = '#98a4b3';
const auto = x => fmt(x, Math.abs(x) >= 100 ? 0 : Math.abs(x) >= 10 ? 1 : Math.abs(x) >= .1 || !x ? 2 : 4);

function steps(lo, hi, n) {
  const p = 10 ** Math.floor(Math.log10((hi - lo) / n)), s = [.5, 1, 2, 5, 10].map(k => k * p).find(k => (hi - lo) / k <= n + 1.5), out = [];
  for (let v = Math.ceil(lo / s - 1e-9) * s; v <= hi + s * 1e-6; v += s) out.push(Math.abs(v) < s * 1e-6 ? 0 : v);
  return [out, Math.max(0, -Math.floor(Math.log10(s) + 1e-9))];
}
function near(d, x) { let i = 0, j = d.length - 1; while (j - i > 1) { const m = (i + j) >> 1; d[m][0] <= x ? i = m : j = m; } return [i, j]; }
function value(d, x) { if (x < d[0][0] || x > d.at(-1)[0]) return null; const [i, j] = near(d, x), h = d[j][0] - d[i][0]; return h ? d[i][1] + (d[j][1] - d[i][1]) * (x - d[i][0]) / h : d[i][1]; }

export class Chart {
  /** o: title, unit, height, x: {label, min, max, fmt}, y: {min, max, log}, series: [{name, color, d, band, dots, dash}], refs: [{y, name}], seek(x) */
  constructor(parent, o) {
    this.o = o; const f = document.createElement('figure'), h = document.createElement('h3'), u = document.createElement('span'); h.textContent = o.title + ' '; u.textContent = o.unit ? `(${o.unit})` : ''; h.append(u); f.append(h);
    if (o.series.length > 1) { const l = document.createElement('div'); l.className = 'legend'; for (const s of o.series) { const e = document.createElement('div'), i = document.createElement('i'); i.style.background = s.color; if (s.band) i.className = 'b'; else if (s.dots) i.className = 'd'; e.append(i, s.name); l.append(e); } f.append(l); }
    this.box = document.createElement('div'); this.box.className = 'plot'; this.box.style.height = (o.height || 130) + 'px'; this.base = document.createElement('canvas'); this.top = document.createElement('canvas'); this.tip = document.createElement('div'); this.tip.className = 'tip'; this.tip.hidden = true; this.box.append(this.base, this.top, this.tip); f.append(this.box); parent.append(f); this.el = f;
    this.box.onpointermove = e => { const b = this.box.getBoundingClientRect(); this.hover(e.clientX - b.left, e.clientY - b.top); }; this.box.onpointerleave = () => { this.tip.hidden = true; this.hx = null; this.last = null; this.cursor(this.cx); };
    if (o.seek) { this.box.style.cursor = 'pointer'; this.box.onclick = e => o.seek(this.inv(e.clientX - this.box.getBoundingClientRect().left)); }
    this.draw(); this.watch = new ResizeObserver(() => this.draw()); this.watch.observe(this.box);
  }
  remove() { this.watch.disconnect(); this.el.remove(); }
  draw() {
    const o = this.o, W = this.W = this.box.clientWidth, H = this.H = this.box.clientHeight, k = Math.min(devicePixelRatio, 2); if (!W) return;
    for (const c of [this.base, this.top]) { c.width = W * k; c.height = H * k; c.getContext('2d').setTransform(k, 0, 0, k, 0, 0); }
    const g = this.base.getContext('2d'), log = o.y.log, L = o.y.wide || 46, R = 8, B = 32, T = 6, { min: x0, max: x1 } = o.x, y0 = log ? Math.log10(o.y.min) : o.y.min, y1 = log ? Math.log10(o.y.max) : o.y.max;
    this.X = x => L + (x - x0) / (x1 - x0) * (W - L - R); this.inv = p => Math.min(Math.max(x0 + (p - L) / (W - L - R) * (x1 - x0), x0), x1); this.Y = y => H - B - ((log ? Math.log10(Math.max(y, 1e-12)) : y) - y0) / (y1 - y0) * (H - B - T);
    g.font = FONT; g.lineWidth = 1; g.fillStyle = DIM; g.textBaseline = 'middle';
    let ys, dy; if (log) { ys = []; const every = Math.ceil((y1 - y0) / 6); for (let e = Math.ceil(y0); e <= y1; e += every) ys.push(10 ** e); } else [ys, dy] = steps(y0, y1, Math.max(2, Math.floor(H / 48)));
    g.textAlign = 'right'; for (const y of ys) { const p = Math.round(this.Y(y)) + .5; g.strokeStyle = '#1e2631'; g.beginPath(); g.moveTo(L, p); g.lineTo(W - R, p); g.stroke(); g.fillText(o.y.fmt ? o.y.fmt(y) : log ? (y >= 1 ? fmt(y) : String(+y.toPrecision(1))) : fmt(y, dy), L - 6, p); }
    const [xs, dx] = steps(x0, x1, 4); g.textBaseline = 'top'; g.textAlign = 'center'; for (const x of xs) { const p = Math.round(this.X(x)) + .5; g.strokeStyle = '#3a4656'; g.beginPath(); g.moveTo(p, H - B); g.lineTo(p, H - B + 3); g.stroke(); g.fillText(o.x.fmt ? o.x.fmt(x) : fmt(x, dx), Math.min(p, W - 14), H - B + 5); }
    g.strokeStyle = '#3a4656'; g.beginPath(); g.moveTo(L, H - B + .5); g.lineTo(W - R, H - B + .5); g.stroke(); g.fillText(o.x.label, (L + W - R) / 2, H - 13);
    g.save(); g.beginPath(); g.rect(L, T - 4, W - L - R + 1, H - B - T + 5); g.clip();
    for (const s of o.series) {
      g.strokeStyle = g.fillStyle = s.color; g.lineWidth = 1.5; g.lineJoin = 'round'; g.setLineDash(s.dash || []);
      if (s.band) { g.globalAlpha = .28; g.beginPath(); s.d.forEach(([x, y], i) => g[i ? 'lineTo' : 'moveTo'](this.X(x), this.Y(y))); for (let i = s.d.length - 1; i >= 0; i--) g.lineTo(this.X(s.d[i][0]), this.Y(-s.d[i][1])); g.fill(); g.globalAlpha = 1; continue; }
      if (s.dots) { for (const [x, y] of s.d) { g.beginPath(); g.arc(this.X(x), this.Y(y), 4, 0, 7); g.fill(); } if (s.dots === 'only') continue; }
      g.beginPath(); if (s.d.length < 2.5 * W) s.d.forEach(([x, y], i) => g[i ? 'lineTo' : 'moveTo'](this.X(x), this.Y(y)));
      else { let col = -1, lo, hi; for (const [x, y] of s.d) { const p = Math.floor(this.X(x)), q = this.Y(y); if (p !== col) { if (col >= 0) { g.lineTo(col, lo); g.lineTo(col, hi); } col = p; lo = hi = q; } else { lo = Math.min(lo, q); hi = Math.max(hi, q); } } g.lineTo(col, lo); g.lineTo(col, hi); }
      g.stroke();
    }
    g.setLineDash([3, 3]); g.lineWidth = 1; g.textAlign = 'right'; g.textBaseline = 'bottom'; for (const r of o.refs || []) { const p = Math.round(this.Y(r.y)) + .5; g.strokeStyle = g.fillStyle = r.color || '#b9c3cf'; g.beginPath(); g.moveTo(L, p); g.lineTo(W - R, p); g.stroke(); g.textAlign = r.left ? 'left' : 'right'; g.textBaseline = r.below ? 'top' : 'bottom'; g.fillText(r.name, r.left ? L + 4 : W - R - 2, p + (r.below ? 3 : -2)); }
    g.restore(); this.last = null; this.cursor(this.cx);
  }
  cursor(x) {
    this.cx = x; if (!this.X) return; const at = this.hx ?? x; const p = at == null ? null : Math.round(this.X(at) * 2) / 2; if (p === this.last) return; this.last = p; const g = this.top.getContext('2d'); g.clearRect(0, 0, this.W, this.H); if (p == null) return;
    g.strokeStyle = this.hx == null ? '#8a97a7' : '#dfe5ec'; g.lineWidth = 1; g.beginPath(); g.moveTo(p, 4); g.lineTo(p, this.H - 32); g.stroke();
    for (const s of this.o.series) if (!s.band && !s.dots) { const y = value(s.d, at); if (y == null) continue; const q = Math.min(Math.max(this.Y(y), 4), this.H - 32); g.fillStyle = s.color; g.strokeStyle = '#0d1117'; g.lineWidth = 2; g.beginPath(); g.arc(p, q, 4, 0, 7); g.fill(); g.stroke(); }
  }
  hover(px, py) {
    const o = this.o; let x = this.inv(px); if (o.series.every(s => s.dots)) { const [i, j] = near(o.series[0].d, x), d = o.series[0].d; x = x - d[i][0] < d[j][0] - x ? d[i][0] : d[j][0]; } this.hx = x; this.cursor(this.cx);
    this.tip.replaceChildren(); const head = document.createElement('div'); head.style.color = DIM; head.textContent = `${o.x.fmt ? o.x.fmt(x) : auto(x)} ${o.x.unit ?? ''}`; this.tip.append(head);
    for (const s of o.series) { const y = value(s.d, x); if (y == null) continue; const l = document.createElement('div'), i = document.createElement('i'); i.style.background = s.color; l.append(i, `${s.band ? '±' : ''}${o.y.fmt ? o.y.fmt(y) : `${auto(y)} ${o.unit || ''}`}${o.series.length > 1 ? '  ' + s.name : ''}`); this.tip.append(l); }
    this.tip.hidden = false; const w = this.tip.offsetWidth; this.tip.style.left = Math.min(Math.max(this.X(x) + (this.X(x) > this.W / 2 ? -w - 10 : 10), 0), this.W - w) + 'px'; this.tip.style.top = '4px';
  }
}

/** Launch-window map: total speed change for every departure and arrival day. */
export function porkchop(c, w, tip) {
  const n = w.leave.length, m = w.arrive.length, Z = (i, j) => w.total[i][j] ?? 6000, lo = w.best.total, g = c.getContext('2d'); let W, H, L = 84, B = 58, T = 44, R = 96, X, Y;
  const day = (d, o) => new Date(d + 'T00:00Z').toLocaleDateString('en-GB', { timeZone: 'UTC', ...o }), ramp = s => { const a = [207, 228, 250], b = [10, 20, 34], k = Math.sqrt(s); return `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * Math.min(k * (i ? 1 : 1.15), 1))).join()})`; };
  const small = document.createElement('canvas'); small.width = n; small.height = m; { const q = small.getContext('2d'); for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) { q.fillStyle = ramp(Math.min((Z(i, j) - lo) / 1800, 1)); q.fillRect(i, m - 1 - j, 1, 1); } }
  const draw = () => {
    const k = Math.min(devicePixelRatio, 2); W = c.clientWidth; H = c.clientHeight; if (!W) return; c.width = W * k; c.height = H * k; g.setTransform(k, 0, 0, k, 0, 0); X = i => L + (i + .5) / n * (W - L - R); Y = j => H - B - (j + .5) / m * (H - B - T);
    g.fillStyle = '#0d1117'; g.fillRect(0, 0, W, H); g.imageSmoothingEnabled = true; g.imageSmoothingQuality = 'high'; g.drawImage(small, L, T, W - L - R, H - B - T);
    g.font = FONT; g.lineWidth = 1; g.save(); g.beginPath(); g.rect(L, T, W - L - R, H - B - T); g.clip();
    for (const v of [1700, 1800, 2000, 2300, 2700, 3200]) {
      g.strokeStyle = v < 2100 ? '#0d1117b0' : '#dfe5ec70'; g.beginPath(); let tag;
      for (let i = 0; i < n - 1; i++) for (let j = 0; j < m - 1; j++) { const p = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]], z = p.map(q => Z(...q)), cut = []; for (let e = 0; e < 4; e++) { const f = (e + 1) % 4; if ((z[e] < v) !== (z[f] < v)) { const s = (v - z[e]) / (z[f] - z[e]); cut.push([X(p[e][0] + s * (p[f][0] - p[e][0])), Y(p[e][1] + s * (p[f][1] - p[e][1]))]); } } for (let e = 0; e + 1 < cut.length; e += 2) { g.moveTo(...cut[e]); g.lineTo(...cut[e + 1]); if (!tag || cut[e][1] < tag[1]) tag = cut[e]; } }
      g.stroke(); if (tag && tag[1] > T + 16) { g.fillStyle = v < 2100 ? '#0d1117' : '#dfe5ec'; g.textAlign = 'center'; g.textBaseline = 'top'; g.fillText(fmt(v), tag[0], tag[1] + 3); }
    }
    g.restore(); g.fillStyle = DIM; g.strokeStyle = '#3a4656'; g.textBaseline = 'top'; g.textAlign = 'center'; w.leave.forEach((d, i) => { if (/-(01|15)$/.test(d)) { g.beginPath(); g.moveTo(X(i), H - B); g.lineTo(X(i), H - B + 5); g.stroke(); g.fillText(day(d, { day: 'numeric', month: 'short' }), X(i), H - B + 9); } }); g.fillText('Departure from Earth, 2013–14', (L + W - R) / 2, H - 22);
    g.textAlign = 'right'; g.textBaseline = 'middle'; let was = ''; w.arrive.forEach((d, j) => { const mo = d.slice(0, 7); if (mo !== was) { was = mo; g.beginPath(); g.moveTo(L - 5, Y(j)); g.lineTo(L, Y(j)); g.stroke(); g.fillText(day(d, { month: 'short' }), L - 9, Y(j)); } }); g.save(); g.translate(22, (T + H - B) / 2); g.rotate(-Math.PI / 2); g.textAlign = 'center'; g.fillText('Arrival at Mars, 2014–15', 0, 0); g.restore();
    const bx = W - R + 26, bh = H - B - T; for (let y = 0; y < bh; y++) { g.fillStyle = ramp(1 - y / bh); g.fillRect(bx, T + y, 10, 1.5); } g.fillStyle = DIM; g.textAlign = 'left'; for (const v of [1700, 2000, 2500, 3000, 3400]) g.fillText(fmt(v), bx + 15, T + bh * (1 - (v - lo) / 1800)); g.fillText('Total Δv, m/s', bx - 34, T - 14);
    g.fillStyle = '#dfe5ec'; g.font = '600 13px -apple-system,"Segoe UI",Roboto,Arial,sans-serif'; g.fillText('Total Δv from parking orbit to Mars orbit', L, 20);
    const pin = (q, name, up, col) => { const x = X(w.leave.indexOf(q.leave)), y = Y(w.arrive.indexOf(q.arrive)); g.strokeStyle = '#0d1117'; g.lineWidth = 2; g.fillStyle = col; g.beginPath(); g.arc(x, y, 5, 0, 7); g.fill(); g.stroke(); const tx = x + 58 * up, ty = y - 46 * up; g.strokeStyle = '#0d1117'; g.lineWidth = 1; g.beginPath(); g.moveTo(x + 5 * up, y - 5 * up); g.lineTo(tx, ty); g.stroke(); const tw = g.measureText(name).width + 14; g.fillStyle = '#0d1117e8'; g.fillRect(up > 0 ? tx : tx - tw, ty - 11, tw, 22); g.fillStyle = '#dfe5ec'; g.textAlign = 'left'; g.fillText(name, (up > 0 ? tx : tx - tw) + 7, ty); };
    pin(w.lambert_same_dates, 'Flown: ' + day(w.lambert_same_dates.leave, { day: 'numeric', month: 'short' }), -1, '#e5a24a'); pin(w.best, 'Minimum: ' + day(w.best.leave, { day: 'numeric', month: 'short' }), 1, '#2f6fb3');
  };
  c.onpointermove = e => { const b = c.getBoundingClientRect(), x = e.clientX - b.left, y = e.clientY - b.top, i = Math.floor((x - L) / (W - L - R) * n), j = Math.floor((H - B - y) / (H - B - T) * m); if (i < 0 || j < 0 || i >= n || j >= m) { tip.hidden = true; return; } const o = { day: 'numeric', month: 'short', year: 'numeric' }, v = w.total[i][j]; tip.replaceChildren(...[`Depart ${day(w.leave[i], o)}`, `Arrive ${day(w.arrive[j], o)}`, `Flight ${Math.round((Date.parse(w.arrive[j]) - Date.parse(w.leave[i])) / 864e5)} days`, v ? `Δv ${fmt(v)} m/s` : 'Δv above 5,000 m/s'].map(s => { const d = document.createElement('div'); d.textContent = s; return d; })); tip.hidden = false; tip.style.left = Math.min(x + 14, W - 150) + 'px'; tip.style.top = Math.min(y + 14, H - 100) + 'px'; };
  c.onpointerleave = () => { tip.hidden = true; }; draw(); return draw;
}
