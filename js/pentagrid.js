// De Bruijn's pentagrid and its dual tiling, side by side; a crossing and its tile, a line and its ribbon.
import { dual, positions, fitCanvas, E, GAMMA } from './tiling.js';

const FAM = ['#23408e', '#b0873a', '#2f7f78', '#a8445c', '#6b5aa6'];
const RG = 3.7;                         // radius of the grid disc in grid units (the tiling is 5/2 times larger)

export function initPentagrid() {
  const cg = document.getElementById('pg-grid'), ct = document.getElementById('pg-tiles');
  const status = document.getElementById('pg-status');
  const gamma = GAMMA;
  const T0 = dual({ box: { x0: -2.5 * RG - 3, x1: 2.5 * RG + 3, y0: -2.5 * RG - 3, y1: 2.5 * RG + 3 }, gamma });
  // keep crossings inside the disc
  const idx = [];
  for (let i = 0; i < T0.n; i++) if (Math.hypot(T0.gx[i], T0.gy[i]) / 2.5 < RG) idx.push(i);
  const P = positions(T0);
  const cross = idx.map(i => {
    const r = T0.rs[2 * i], s = T0.rs[2 * i + 1];
    return { i, r, s, nr: T0.base[5 * i + r] + 1, ns: T0.base[5 * i + s] + 1, x: T0.gx[i] / 2.5, y: T0.gy[i] / 2.5 };
  });
  let cx = 0, cy = 0;
  for (const c of cross) { const o = 8 * c.i; cx += (P[o] + P[o + 4]) / 2; cy += (P[o + 1] + P[o + 5]) / 2; }
  cx /= cross.length; cy /= cross.length;
  // lines meeting the disc
  const lines = [];
  for (let k = 0; k < 5; k++) {
    for (let n = Math.floor(-RG + gamma[k]) - 1; n <= Math.ceil(RG + gamma[k]) + 1; n++) {
      const d = n - gamma[k];
      if (Math.abs(d) < RG) lines.push({ k, n, d, hl: Math.sqrt(RG * RG - d * d) });
    }
  }
  let sel = null, G = null, Tv = null;

  function sizes() {
    const W = cg.parentElement.clientWidth;
    return Math.min(W, 520);
  }

  function render() {
    const S = sizes();
    G = fitCanvas(cg, cg.parentElement.clientWidth, S);
    Tv = fitCanvas(ct, ct.parentElement.clientWidth, S);
    const sg = (S / 2 - 14) / RG, gx0 = G.w / 2, gy0 = S / 2;
    const st = (S / 2 - 14) / (2.5 * RG + 1.2), tx0 = Tv.w / 2 - cx * st, ty0 = S / 2 + cy * st;
    G.map = (x, y) => [gx0 + x * sg, gy0 - y * sg]; G.sg = sg;
    Tv.map = (x, y) => [tx0 + x * st, ty0 - y * st]; Tv.st = st;
    // grid
    const g = G.ctx;
    g.fillStyle = '#f6f1e7'; g.fillRect(0, 0, G.w, G.h);
    const onLine = (c, L) => (c.r === L.k && c.nr === L.n) || (c.s === L.k && c.ns === L.n);
    const selLines = sel ? (sel.type === 'line' ? [sel.line] : lines.filter(L => (L.k === sel.c.r && L.n === sel.c.nr) || (L.k === sel.c.s && L.n === sel.c.ns))) : [];
    for (const L of lines) {
      const e = E[L.k], p = [-e[1], e[0]];
      const a = G.map(L.d * e[0] - L.hl * p[0], L.d * e[1] - L.hl * p[1]);
      const b = G.map(L.d * e[0] + L.hl * p[0], L.d * e[1] + L.hl * p[1]);
      const on = selLines.includes(L);
      g.strokeStyle = FAM[L.k]; g.globalAlpha = sel && !on ? 0.35 : 0.9; g.lineWidth = on ? 3 : 1.4;
      g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.stroke();
    }
    g.globalAlpha = 1;
    if (sel && sel.type === 'cross') {
      const q = G.map(sel.c.x, sel.c.y);
      g.beginPath(); g.arc(...q, 6, 0, 2 * Math.PI); g.fillStyle = '#18203a'; g.fill();
    }
    // tiling
    const t = Tv.ctx;
    t.fillStyle = '#f6f1e7'; t.fillRect(0, 0, Tv.w, Tv.h);
    for (const c of cross) {
      const o = 8 * c.i;
      t.beginPath();
      for (let j = 0; j < 4; j++) { const q = Tv.map(P[o + 2 * j], P[o + 2 * j + 1]); j ? t.lineTo(...q) : t.moveTo(...q); }
      t.closePath();
      let fill = T0.thin[c.i] ? '#d3dae9' : '#fbf8f1';
      if (sel) {
        const ls = selLines.filter(L => onLine(c, L));
        if (ls.length === 2 || (sel.type === 'cross' && sel.c === c)) fill = '#18203a';
        else if (ls.length === 1) fill = FAM[ls[0].k];
      }
      t.fillStyle = fill; t.fill();
      t.strokeStyle = '#3a4058'; t.lineWidth = 0.8; t.stroke();
    }
  }

  function pickGrid(px, py) {
    const sg = G.sg, x = (px - G.w / 2) / sg, y = -(py - G.h / 2) / sg;
    let best = null, bd = 14 / sg;
    for (const c of cross) { const d = Math.hypot(c.x - x, c.y - y); if (d < bd) { bd = d; best = c; } }
    if (best) return { type: 'cross', c: best };
    let bl = null, bdl = 7 / sg;
    if (Math.hypot(x, y) > RG) return null;
    for (const L of lines) { const d = Math.abs(x * E[L.k][0] + y * E[L.k][1] - L.d); if (d < bdl) { bdl = d; bl = L; } }
    return bl ? { type: 'line', line: bl } : null;
  }
  function pickTile(px, py) {
    for (const c of cross) {
      const o = 8 * c.i, q = [0, 1, 2, 3].map(j => Tv.map(P[o + 2 * j], P[o + 2 * j + 1]));
      let inside = true;
      for (let j = 0; j < 4; j++) {
        const a = q[j], b = q[(j + 1) % 4];
        if ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0]) > 0) { inside = false; break; }
      }
      if (inside) return { type: 'cross', c };
      inside = true;
      for (let j = 0; j < 4; j++) {
        const a = q[j], b = q[(j + 1) % 4];
        if ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0]) < 0) { inside = false; break; }
      }
      if (inside) return { type: 'cross', c };
    }
    return null;
  }
  const NAMES = ['first', 'second', 'third', 'fourth', 'fifth'];
  function describe() {
    if (!sel) return 'Point at a crossing or a tile, or at a line of the grid.';
    if (sel.type === 'line') return `A line of the ${NAMES[sel.line.k]} family, and its ribbon of tiles.`;
    const c = sel.c, thin = T0.thin[c.i];
    return `A crossing of the ${NAMES[c.r]} and ${NAMES[c.s]} families, ${thin ? 'which meet at 36°: a thin tile' : 'which meet at 72°: a fat tile'}.`;
  }
  function handler(pick) {
    return ev => {
      const r = ev.currentTarget.getBoundingClientRect();
      const s = pick(ev.clientX - r.left, ev.clientY - r.top);
      const same = (s && sel && s.type === sel.type && (s.c === sel.c && s.line === sel.line));
      if (!same) { sel = s; render(); status.textContent = describe(); }
    };
  }
  cg.addEventListener('pointermove', handler(pickGrid)); cg.addEventListener('pointerdown', handler(pickGrid));
  ct.addEventListener('pointermove', handler(pickTile)); ct.addEventListener('pointerdown', handler(pickTile));
  window.addEventListener('resize', render);
  render();
  status.textContent = describe();
}
