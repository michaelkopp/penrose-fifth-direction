// The title, painted into a tiling: c follows the letters (0 outside, 0.45 inside) and is raised
// from zero in a few steps, so that the tiles turn over into the letters.
import { dual, stars, positions, draw, fitCanvas, GridField, greyToC, INK, GAMMA_SYM, prefersReducedMotion } from './tiling.js';

class Scaled {
  constructor(F, t) { this.F = F; this.t = t; this.cmin = F.cmin * t; this.cmax = F.cmax * t; }
  sample(X, Y, out) { this.F.sample(X, Y, out); out[0] *= this.t; out[1] *= this.t; out[2] *= this.t; }
}

export function initHero() {
  const hero = document.getElementById('hero');
  const canvas = document.getElementById('hero-canvas');
  const again = document.getElementById('hero-again');
  let job = 0, state = null;

  function layout() {
    const W = canvas.parentElement.clientWidth, H = canvas.getBoundingClientRect().height || 600;
    const e = W >= 1100 ? 5.2 : W >= 700 ? 4.6 : 2.9;               // px per tile edge
    const hw = W / 2 / e + 3, hh = H / 2 / e + 3;                // half extent in edge lengths
    const h = 0.5;
    const nx = Math.ceil(2 * hw / h) + 1, ny = Math.ceil(2 * hh / h) + 1;
    if (W < 600) {
      // narrow screens: a five-fold flower instead of the letters, which would be too small to read
      const vals = new Float32Array(nx * ny), R = (Math.min(hw, hh) - 3) / 1.16;
      for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
        const X = -hw + ix * h, Y = -hh + iy * h, r = Math.hypot(X, Y) / R, th = Math.atan2(Y, X);
        const rho = 0.45 + 0.55 * Math.cos(2.5 * (th - Math.PI / 2)) ** 2;
        let g = r < rho ? 0.25 + 0.75 * (r / rho) ** 2 : 0;
        if (r < 0.16) g = 1;
        if (r > 1.02 && r < 1.1) g = 0.75;
        vals[iy * nx + ix] = greyToC(g);
      }
      hero.classList.add('motif');
      return { W, H, e, hw, hh, F: new GridField(vals, nx, ny, -hw, -hh, h, 0.9) };
    }
    hero.classList.remove('motif');
    // letters, drawn on a sample grid (one pixel per sample, rows upwards)
    const off = document.createElement('canvas'); off.width = nx; off.height = ny;
    const g = off.getContext('2d');
    const lines = W / H > 1.45 ? ['The fifth', 'direction'] : ['The', 'fifth', 'direction'];
    const usableW = (W / e) / h * 0.86, usableH = (H / e) / h * 0.78;
    g.font = '700 100px Adventor, "Century Gothic", sans-serif';
    if ('letterSpacing' in g) g.letterSpacing = '7px';
    const wmax = Math.max(...lines.map(s => g.measureText(s).width));
    let fs = Math.min(100 * usableW / wmax, usableH / (lines.length * 1.02));
    g.font = `700 ${fs}px Adventor, "Century Gothic", sans-serif`;
    g.textAlign = 'center'; g.textBaseline = 'alphabetic'; g.fillStyle = '#000';
    if ('letterSpacing' in g) g.letterSpacing = `${(0.07 * fs).toFixed(1)}px`;
    const lh = fs * 1.0, total = lh * lines.length;
    // vertical centring on the cap height
    const top = ny / 2 - total / 2 + fs * 0.78;
    lines.forEach((s, i) => g.fillText(s, nx / 2, top + i * lh));
    const img = g.getImageData(0, 0, nx, ny).data;
    const vals = new Float32Array(nx * ny);
    for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
      vals[iy * nx + ix] = greyToC(img[4 * ((ny - 1 - iy) * nx + ix) + 3] / 255);   // flip rows: Y upwards
    }
    const F = new GridField(vals, nx, ny, -hw, -hh, h, 0.75);
    return { W, H, e, hw, hh, F };
  }

  function render(L, t) {
    const { ctx, w, h } = fitCanvas(canvas, L.W, L.H);
    const T = dual({ box: { x0: -L.hw, x1: L.hw, y0: -L.hh, y1: L.hh }, gamma: GAMMA_SYM, field: t > 0 ? new Scaled(L.F, t) : null });
    const S = stars(T), P = positions(T);
    ctx.fillStyle = INK['00']; ctx.fillRect(0, 0, w, h);
    draw(ctx, T, P, { scale: L.e, ox: w / 2, oy: h / 2 }, i => INK[`${S.ink[i]}${T.thin[i]}`],
      { colour: '#b3b8c7', width: 0.45 });
  }

  async function run(animate) {
    const my = ++job;
    try { await document.fonts.load('700 100px Adventor'); } catch (e) { /* system font fallback */ }
    if (my !== job) return;
    const L = layout(); state = L;
    if (!animate || prefersReducedMotion()) { render(L, 1); hero.classList.add('painted'); again.hidden = hero.classList.contains('motif'); return; }
    render(L, 0);
    const steps = 6;
    hero.classList.add('painted');
    for (let k = 1; k <= steps; k++) {
      await new Promise(r => requestAnimationFrame(() => setTimeout(r, 30)));
      if (my !== job) return;
      const u = k / steps, t = u * u * (3 - 2 * u);
      const t0 = performance.now(); render(L, t); if (window.__debugHero) console.log('frame', k, (performance.now() - t0).toFixed(0), 'ms');
    }
    again.hidden = hero.classList.contains('motif');
  }

  again.addEventListener('click', () => run(true));
  let rt = null, lastW = canvas.parentElement.clientWidth;
  window.addEventListener('resize', () => {
    clearTimeout(rt);
    rt = setTimeout(() => {
      const W = canvas.parentElement.clientWidth;
      if (Math.abs(W - lastW) > 40) { lastW = W; run(false); }
    }, 250);
  });
  run(true);
}
