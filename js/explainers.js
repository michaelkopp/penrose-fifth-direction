// The two tiles, and the one-dimensional cut and projection.
import { fitCanvas, TAU } from './tiling.js';

export function initTwoTiles() {
  const svg = document.getElementById('two-tiles');
  const L = 112, d = Math.PI / 180;
  const rh = (x0, y0, a) => [[x0, y0], [x0 + L, y0], [x0 + L + L * Math.cos(a * d), y0 - L * Math.sin(a * d)], [x0 + L * Math.cos(a * d), y0 - L * Math.sin(a * d)]];
  const fat = rh(40, 150, 72), thin = rh(292, 150, 36);
  const poly = (p, fill) => `<polygon points="${p.map(q => q.map(v => v.toFixed(1)).join(',')).join(' ')}" fill="${fill}" stroke="#18203a" stroke-width="1.3" stroke-linejoin="round"/>`;
  const at = (P, k, dist, text, col) => {
    const V = P[k], A = P[(k + 1) % 4], B = P[(k + 3) % 4];
    const ua = [A[0] - V[0], A[1] - V[1]], ub = [B[0] - V[0], B[1] - V[1]];
    const na = Math.hypot(...ua), nb = Math.hypot(...ub);
    let u = [ua[0] / na + ub[0] / nb, ua[1] / na + ub[1] / nb]; const nu = Math.hypot(...u); u = [u[0] / nu, u[1] / nu];
    return `<text x="${(V[0] + dist * u[0]).toFixed(1)}" y="${(V[1] + dist * u[1]).toFixed(1)}" font-family="Adventor, sans-serif" font-size="14" fill="${col}" text-anchor="middle" dominant-baseline="central">${text}</text>`;
  };
  const name = (P, text) => `<text x="${((P[0][0] + P[2][0]) / 2).toFixed(1)}" y="172" font-family="Adventor, sans-serif" font-size="14" fill="#545d75" text-anchor="middle">${text}</text>`;
  svg.innerHTML = poly(fat, '#fbf8f1') + poly(thin, '#23408e') +
    at(fat, 0, 28, '72°', '#18203a') + at(fat, 1, 24, '108°', '#18203a') +
    at(thin, 0, 54, '36°', '#f6f1e7') + at(thin, 1, 22, '144°', '#f6f1e7') +
    name(fat, 'fat') + name(thin, 'thin');
}

// ---------------------------------------------------------------------------------------------------------
// Z^2 cut by a line of slope m; the lattice point K is kept when the line passes through the unit square
// K + [0,1)^2, i.e. when t(K) = -K_1 sin a + K_2 cos a lies in (t0 - cos a, t0 + sin a].
export function initCutProject() {
  const canvas = document.getElementById('cp-canvas');
  const slope = document.getElementById('cp-slope'), slopeV = document.getElementById('cp-slope-v');
  const shift = document.getElementById('cp-shift');
  const seqEl = document.getElementById('cp-seq');
  const presets = [...document.querySelectorAll('#cp-slopes button')];
  const FRAC = [[1, 2], [3, 5], [5, 8], [2, 3], [1, 3], [3, 4], [2, 5], [1, 4], [4, 5], [3, 8], [5, 13], [8, 13]];

  function render() {
    const m = +slope.value, sh = +shift.value;
    const W = canvas.parentElement.clientWidth, H = W < 640 ? 280 : 330;
    const { ctx } = fitCanvas(canvas, W, H);
    const s = W < 640 ? 34 : 52;                       // px per lattice unit
    const a = Math.atan(m), ca = Math.cos(a), sa = Math.sin(a);
    // the strip is the band (tl, th] of t = -i sin a + j cos a; the cut runs along its middle
    const t0 = sh * (ca + sa);
    const tl = t0 - ca, th = t0 + sa, tm = (tl + th) / 2;
    const yc = H * 0.56, x0 = 18;
    // frame of the cut: u along it, t across it
    const SX = u => x0 + u * s, SY = t => yc - (t - tm) * s;
    const ui = (i, j) => i * ca + j * sa, ti = (i, j) => -i * sa + j * ca;
    ctx.fillStyle = '#f6f1e7'; ctx.fillRect(0, 0, W, H);
    const umin = -x0 / s - 1, umax = (W - x0) / s + 1, tlo = tm - (H - yc) / s - 1, thi = tm + yc / s + 1;
    const ic = [[umin, tlo], [umin, thi], [umax, tlo], [umax, thi]].map(([u, t]) => [u * ca - t * sa, u * sa + t * ca]);
    const i0 = Math.floor(Math.min(...ic.map(q => q[0]))), i1 = Math.ceil(Math.max(...ic.map(q => q[0])));
    const j0 = Math.floor(Math.min(...ic.map(q => q[1]))), j1 = Math.ceil(Math.max(...ic.map(q => q[1])));
    // faint square grid
    ctx.strokeStyle = 'rgba(84, 93, 117, 0.16)'; ctx.lineWidth = 1;
    ctx.beginPath();
    for (let i = i0; i <= i1; i++) { ctx.moveTo(SX(ui(i, j0)), SY(ti(i, j0))); ctx.lineTo(SX(ui(i, j1)), SY(ti(i, j1))); }
    for (let j = j0; j <= j1; j++) { ctx.moveTo(SX(ui(i0, j)), SY(ti(i0, j))); ctx.lineTo(SX(ui(i1, j)), SY(ti(i1, j))); }
    ctx.stroke();
    // strip
    ctx.fillStyle = 'rgba(176, 135, 58, 0.15)'; ctx.fillRect(0, SY(th), W, SY(tl) - SY(th));
    ctx.strokeStyle = 'rgba(176, 135, 58, 0.6)'; ctx.setLineDash([4, 4]);
    for (const t of [tl, th]) { ctx.beginPath(); ctx.moveTo(0, SY(t)); ctx.lineTo(W, SY(t)); ctx.stroke(); }
    ctx.setLineDash([]);
    // the cut
    ctx.strokeStyle = '#18203a'; ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(0, yc); ctx.lineTo(W, yc); ctx.stroke();
    // lattice points; kept ones
    const kept = [];
    for (let i = i0; i <= i1; i++) for (let j = j0; j <= j1; j++) {
      const u = ui(i, j), t = ti(i, j);
      if (u < umin || u > umax || t < tlo || t > thi) continue;
      const k = t > tl && t <= th;
      if (k) kept.push([i, j, u, t]);
      ctx.beginPath(); ctx.arc(SX(u), SY(t), k ? 3.8 : 1.9, 0, 2 * Math.PI);
      ctx.fillStyle = k ? '#18203a' : '#8f96a8'; ctx.fill();
    }
    kept.sort((A, B) => A[2] - B[2]);
    // staircase and drop lines
    ctx.strokeStyle = '#18203a'; ctx.lineWidth = 1.5;
    ctx.beginPath(); kept.forEach(([, , u, t], n) => n ? ctx.lineTo(SX(u), SY(t)) : ctx.moveTo(SX(u), SY(t))); ctx.stroke();
    ctx.strokeStyle = 'rgba(24, 32, 58, 0.4)'; ctx.lineWidth = 0.8; ctx.setLineDash([2, 3]);
    for (const [, , u, t] of kept) { ctx.beginPath(); ctx.moveTo(SX(u), SY(t)); ctx.lineTo(SX(u), yc); ctx.stroke(); }
    ctx.setLineDash([]);
    // the shadow on the cut: long pieces (cobalt) and short pieces (brass)
    let seq = '';
    ctx.lineWidth = 7;
    for (let n = 1; n < kept.length; n++) {
      const A = kept[n - 1], B = kept[n], long = B[0] - A[0] === 1;
      ctx.strokeStyle = long ? '#23408e' : '#b0873a';
      ctx.beginPath(); ctx.moveTo(SX(A[2]) + 1, yc); ctx.lineTo(SX(B[2]) - 1, yc); ctx.stroke();
      if (SX(A[2]) > 0 && SX(B[2]) < W) seq += long ? 'L' : 'S';
    }
    slopeV.textContent = m.toFixed(3);
    let note;
    const g = Math.abs(m - 1 / TAU) < 0.0015;
    const fr = FRAC.find(([p, q]) => Math.abs(m - p / q) < 0.0015);
    if (g) note = 'Golden slope: the Fibonacci chain, which never repeats.';
    else if (fr) note = `Slope ${fr[0]}/${fr[1]}: the pattern repeats every ${fr[0] + fr[1]} pieces.`;
    else note = 'A fraction gives a repeating pattern, any other slope one that never repeats.';
    seqEl.innerHTML = seq.replace(/L/g, '<b>L</b>').replace(/S/g, '<i>S</i>') + `<br><span class="status">${note}</span>`;
    presets.forEach(b => b.setAttribute('aria-pressed', Math.abs(+b.dataset.s - m) < 0.0015 ? 'true' : 'false'));
  }
  presets.forEach(b => b.addEventListener('click', () => { slope.value = b.dataset.s; render(); }));
  slope.addEventListener('input', render); shift.addEventListener('input', render);
  window.addEventListener('resize', render);
  render();
}

// ---------------------------------------------------------------------------------------------------------
// The original picture over the painted tiling, with a divider that can be dragged.
export function initCompare() {
  const box = document.getElementById('cmp'), top = document.getElementById('cmp-top');
  const handle = document.getElementById('cmp-handle'), range = document.getElementById('cmp-range');
  const set = v => {
    v = Math.max(0, Math.min(100, v));
    top.style.clipPath = `inset(0 ${100 - v}% 0 0)`; handle.style.left = v + '%'; range.value = v;
  };
  let drag = false;
  const at = ev => { const r = box.getBoundingClientRect(); set(100 * (ev.clientX - r.left) / r.width); };
  box.addEventListener('pointerdown', ev => { drag = true; box.setPointerCapture(ev.pointerId); at(ev); });
  box.addEventListener('pointermove', ev => { if (drag) at(ev); });
  box.addEventListener('pointerup', () => { drag = false; });
  box.addEventListener('pointercancel', () => { drag = false; });
  range.addEventListener('input', () => set(+range.value));
  set(+range.value);
}
