// Generalised Penrose tilings for a chosen offset sum c; the tone ladder; the pentagon of admissible slopes.
import { dual, stars, positions, draw, fitCanvas, popcount, greyToC, INK, PLAIN, GAMMA, E, TAU } from './tiling.js';

export function initFifth() {
  const canvas = document.getElementById('fd-canvas');
  const cIn = document.getElementById('fd-c'), cV = document.getElementById('fd-c-v');
  const status = document.getElementById('fd-status');
  const styleBtns = [...document.querySelectorAll('#fd-style button')];
  let style = 'ink';
  function render() {
    const c = +cIn.value;
    const W = canvas.parentElement.clientWidth, H = W < 640 ? 360 : 470;
    const e = W < 640 ? 13 : 17;
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    const hw = w / 2 / e + 2, hh = h / 2 / e + 2;
    const T = dual({ box: { x0: -hw, x1: hw, y0: -hh, y1: hh }, gamma: GAMMA, c });
    const S = stars(T), P = positions(T);
    const pal = style === 'ink' ? INK : PLAIN;
    ctx.fillStyle = '#f6f1e7'; ctx.fillRect(0, 0, w, h);
    draw(ctx, T, P, { scale: e, ox: w / 2, oy: h / 2 }, i => pal[`${S.ink[i]}${T.thin[i]}`], { colour: '#5b6175', width: 0.7 });
    // counts over the visible part
    let n = 0, dark = 0;
    for (let i = 0; i < T.n; i++) {
      if (Math.abs(T.gx[i]) < hw - 2 && Math.abs(T.gy[i]) < hh - 2) { n++; dark += S.ink[i]; }
    }
    let ten = 0;
    for (const [, m] of S.masks) if (popcount(m) === 10) ten++;
    cV.textContent = c.toFixed(3);
    const where = c < 0.004 || c > 0.996 ? 'a Penrose tiling' : Math.abs(c - 0.5) < 0.004 ? 'halfway between two Penrose tilings' : 'a generalised Penrose tiling';
    status.innerHTML = `<strong>${where}</strong>. Dark tiles: ${Math.round(100 * dark / n)} %. Stars of ten thin rhombi: ${ten}.`;
  }
  cIn.addEventListener('input', render);
  styleBtns.forEach(b => b.addEventListener('click', () => {
    style = b.dataset.v; styleBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); render();
  }));
  window.addEventListener('resize', render);
  render();
}

export function initLadder() {
  const box = document.getElementById('ladder');
  const cells = [];
  for (let k = 0; k < 10; k++) {
    const g = k / 9, c = greyToC(g);
    const fig = document.createElement('figure');
    const cv = document.createElement('canvas');
    cv.setAttribute('aria-label', `tiling with c = ${c.toFixed(2)}`);
    const lab = document.createElement('div'); lab.className = 'lab'; lab.textContent = `c = ${c.toFixed(2)}`;
    fig.append(cv, lab); box.append(fig); cells.push([cv, c]);
  }
  function render() {
    for (const [cv, c] of cells) {
      const W = cv.parentElement.clientWidth;
      const { ctx, w, h } = fitCanvas(cv, W, W);
      const e = Math.max(4, W / 15);
      const hw = w / 2 / e + 2;
      const T = dual({ box: { x0: -hw, x1: hw, y0: -hw, y1: hw }, gamma: GAMMA, c });
      const S = stars(T), P = positions(T);
      draw(ctx, T, P, { scale: e, ox: w / 2, oy: h / 2 }, i => INK[`${S.ink[i]}${T.thin[i]}`], { colour: '#5b6175', width: 0.5 });
    }
  }
  window.addEventListener('resize', render);
  render();
}

// The admissible slopes of c: det(e_r + g/2, e_s + g/2) must keep the sign of det(e_r, e_s) for all pairs;
// the binding pairs are the thin ones, and the region is a regular pentagon with vertices at 72k degrees,
// circumradius 2/tau^2 and inradius 1/tau.
const THIN = [[0, 2], [1, 3], [2, 4], [0, 3], [1, 4]];
const THIN_COL = ['#23408e', '#b0873a', '#2f7f78', '#a8445c', '#6b5aa6'];
const thinKind = (r, s) => THIN.findIndex(([a, b]) => a === r && b === s);

export function initLimit() {
  const cp = document.getElementById('lim-pent'), ct = document.getElementById('lim-tiles');
  const status = document.getElementById('lim-status');
  let g = [0.42, 0.18];
  const RV = 2 / (TAU * TAU);
  let Pp = null;
  function render() {
    const Wp = cp.parentElement.clientWidth, S = Math.min(Wp, 320);
    Pp = fitCanvas(cp, Wp, S);
    const k = Pp.ctx, R = S / 2 - 18, sc = R / 1.0, x0 = Pp.w / 2, y0 = S / 2;
    Pp.map = (x, y) => [x0 + x * sc, y0 - y * sc]; Pp.inv = (px, py) => [(px - x0) / sc, -(py - y0) / sc];
    k.fillStyle = '#f6f1e7'; k.fillRect(0, 0, Pp.w, Pp.h);
    k.strokeStyle = '#c5cad4'; k.lineWidth = 1;
    k.beginPath(); k.moveTo(...Pp.map(-1, 0)); k.lineTo(...Pp.map(1, 0)); k.moveTo(...Pp.map(0, -1)); k.lineTo(...Pp.map(0, 1)); k.stroke();
    const V = [0, 1, 2, 3, 4].map(j => [RV * Math.cos(2 * Math.PI * j / 5), RV * Math.sin(2 * Math.PI * j / 5)]);
    k.beginPath(); V.forEach((q, j) => j ? k.lineTo(...Pp.map(...q)) : k.moveTo(...Pp.map(...q))); k.closePath();
    k.fillStyle = 'rgba(35, 64, 142, 0.10)'; k.fill();
    // each edge in the colour of the thin tile that vanishes there
    k.lineWidth = 3.5; k.lineCap = 'round';
    for (let j = 0; j < 5; j++) {
      const A = V[j], B = V[(j + 1) % 5], mid = Math.atan2(A[1] + B[1], A[0] + B[0]);
      let best = 0, bd = 9;
      THIN.forEach(([r, s2], q) => {
        const dx = E[r][0] - E[s2][0], dy = E[r][1] - E[s2][1], det = E[r][0] * E[s2][1] - E[r][1] * E[s2][0];
        const n = [-dy / 2, dx / 2], f = [-det * n[0] / (n[0] ** 2 + n[1] ** 2), -det * n[1] / (n[0] ** 2 + n[1] ** 2)];
        const dd = Math.abs(Math.atan2(Math.sin(Math.atan2(f[1], f[0]) - mid), Math.cos(Math.atan2(f[1], f[0]) - mid)));
        if (dd < bd) { bd = dd; best = q; }
      });
      k.strokeStyle = THIN_COL[best];
      k.beginPath(); k.moveTo(...Pp.map(...A)); k.lineTo(...Pp.map(...B)); k.stroke();
    }
    k.font = '12px Adventor, sans-serif'; k.fillStyle = '#545d75'; k.textAlign = 'left';
    k.fillText('0.76', ...Pp.map(RV + 0.03, 0.03));
    k.textAlign = 'right'; k.fillText('0.62', ...Pp.map(-1 / TAU - 0.03, 0.03));
    // arrow and handle
    k.strokeStyle = '#18203a'; k.lineWidth = 1.5;
    k.beginPath(); k.moveTo(...Pp.map(0, 0)); k.lineTo(...Pp.map(g[0], g[1])); k.stroke();
    k.beginPath(); k.arc(...Pp.map(g[0], g[1]), 8, 0, 2 * Math.PI); k.fillStyle = '#b0873a'; k.fill();
    k.strokeStyle = '#18203a'; k.lineWidth = 1; k.stroke();
    // ramp tiling
    const Wt = ct.parentElement.clientWidth, Ht = Math.max(S, 300);
    const Q = fitCanvas(ct, Wt, Ht), e = Wt < 500 ? 11 : 14;
    const hw = Q.w / 2 / e + 2, hh = Q.h / 2 / e + 2;
    const T = dual({ box: { x0: -hw, x1: hw, y0: -hh, y1: hh }, gamma: GAMMA, ramp: g });
    const P = positions(T);
    Q.ctx.fillStyle = '#f6f1e7'; Q.ctx.fillRect(0, 0, Q.w, Q.h);
    const view = { scale: e, ox: Q.w / 2, oy: Q.h / 2 };
    draw(Q.ctx, T, P, view, i => T.flipped[i] ? null : T.thin[i] ? THIN_COL[thinKind(T.rs[2 * i], T.rs[2 * i + 1])] : '#fbf8f1', { colour: '#6b7186', width: 0.6 });
    draw(Q.ctx, T, P, view, i => T.flipped[i] ? 'rgba(224, 49, 49, 0.78)' : null, { colour: '#5c0f0f', width: 0.9 });
    let nf = 0, n = 0;
    for (let i = 0; i < T.n; i++) if (Math.abs(T.gx[i]) < hw - 2 && Math.abs(T.gy[i]) < hh - 2) { n++; nf += T.flipped[i]; }
    const mag = Math.hypot(g[0], g[1]);
    status.innerHTML = nf === 0
      ? `<strong>Every tile fits.</strong> c changes by ${mag.toFixed(2)} per tile edge, and the arrow is inside the pentagon.`
      : `<strong>${nf} tiles overlap.</strong> c changes by ${mag.toFixed(2)} per tile edge, and the arrow has left the pentagon.`;
  }
  let drag = false;
  const move = ev => {
    const r = cp.getBoundingClientRect();
    let [x, y] = Pp.inv(ev.clientX - r.left, ev.clientY - r.top);
    const m = Math.hypot(x, y); if (m > 0.98) { x *= 0.98 / m; y *= 0.98 / m; }
    g = [x, y]; render();
  };
  cp.addEventListener('pointerdown', ev => { drag = true; cp.setPointerCapture(ev.pointerId); move(ev); });
  cp.addEventListener('pointermove', ev => { if (drag) move(ev); });
  cp.addEventListener('pointerup', () => { drag = false; });
  cp.tabIndex = 0;
  cp.addEventListener('keydown', ev => {
    const d = 0.02, map = { ArrowLeft: [-d, 0], ArrowRight: [d, 0], ArrowUp: [0, d], ArrowDown: [0, -d] };
    if (map[ev.key]) { ev.preventDefault(); g = [g[0] + map[ev.key][0], g[1] + map[ev.key][1]]; render(); }
  });
  window.addEventListener('resize', render);
  render();
}
