// Golden roofs: every corner K of a rhombus tiling is lifted to (sum K_k e_k, lambda sum K_k).  At lambda = 1/2
// every tile becomes a golden rhombus.  Orthographic view, painter's algorithm, drag to turn.
import { fitCanvas, E } from './tiling.js';

const MODELS = {
  disc: { file: 'data/roof_disc.json', el: 34, az: -62 },
  pyramid: { file: 'data/roof_pyramid.json', el: 22, az: -62 },
  staircase: { file: 'data/roof_staircase.json', el: 30, az: -62 },
};
const ALU = [190, 197, 208], BRASS = [201, 160, 82];

export function initRoof() {
  const canvas = document.getElementById('roof-canvas');
  const lift = document.getElementById('roof-lift'), liftV = document.getElementById('roof-lift-v');
  const status = document.getElementById('roof-status');
  const btns = [...document.querySelectorAll('#roof-model button')];
  const cache = {};
  let model = null, name = 'disc', az = -62, el = 34, dirty = true, geom = null;

  async function load(n) {
    if (!cache[n]) cache[n] = window.ROOF_DATA ? Promise.resolve(window.ROOF_DATA[n]) : fetch(MODELS[n].file).then(r => r.json());
    return cache[n];
  }

  // corner positions for the current lift
  function build() {
    const lam = +lift.value, t = model.tiles, n = t.length;
    const V = new Float32Array(12 * n), thin = new Uint8Array(n);
    let mx = 0, my = 0, mz = 0;
    for (let i = 0; i < n; i++) {
      const q = t[i], r = q[5], s = q[6];
      let x = 0, y = 0, sum = 0;
      for (let k = 0; k < 5; k++) { x += q[k] * E[k][0]; y += q[k] * E[k][1]; sum += q[k]; }
      x -= model.offset[0]; y -= model.offset[1];
      const c = [[0, 0, 0], [E[r][0], E[r][1], 1], [E[r][0] + E[s][0], E[r][1] + E[s][1], 2], [E[s][0], E[s][1], 1]];
      for (let j = 0; j < 4; j++) {
        V[12 * i + 3 * j] = x + c[j][0]; V[12 * i + 3 * j + 1] = y + c[j][1]; V[12 * i + 3 * j + 2] = lam * (sum + c[j][2]);
      }
      thin[i] = ((s - r + 5) % 5 === 2 || (s - r + 5) % 5 === 3) ? 1 : 0;
      mx += x; my += y; mz += lam * sum;
    }
    mx /= n; my /= n; mz /= n;
    let rad = 0, zr = 0;
    for (let i = 0; i < 4 * n; i++) {
      V[3 * i] -= mx; V[3 * i + 1] -= my; V[3 * i + 2] -= mz;
      rad = Math.max(rad, Math.hypot(V[3 * i], V[3 * i + 1])); zr = Math.max(zr, Math.abs(V[3 * i + 2]));
    }
    geom = { V, thin, n, rad, zr };
  }

  function render() {
    if (!model) return;
    if (dirty) { build(); dirty = false; }
    const W = canvas.parentElement.clientWidth, H = W < 640 ? 380 : 540;
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    ctx.fillStyle = '#161a26'; ctx.fillRect(0, 0, w, h);
    const { V, thin, n, rad, zr } = geom;
    const a = az * Math.PI / 180, b = el * Math.PI / 180;
    const ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b);
    const scale = Math.min(0.94 * w / (2 * rad), 0.9 * h / (2 * rad * sb + 2 * zr * cb));
    const Lv = [-0.42, 0.55, 0.72], ln = Math.hypot(...Lv); Lv[0] /= ln; Lv[1] /= ln; Lv[2] /= ln;
    const sx = new Float32Array(4 * n), sy = new Float32Array(4 * n), depth = new Float32Array(n), order = new Uint32Array(n);
    const shade = new Array(n);
    for (let i = 0; i < n; i++) {
      let dsum = 0;
      for (let j = 0; j < 4; j++) {
        const o = 12 * i + 3 * j, x = V[o], y = V[o + 1], z = V[o + 2];
        const x1 = ca * x - sa * y, y1 = sa * x + ca * y;
        sx[4 * i + j] = w / 2 + scale * x1;
        sy[4 * i + j] = h / 2 - scale * (y1 * sb + z * cb);
        dsum += -y1 * cb + z * sb;
      }
      depth[i] = dsum / 4; order[i] = i;
      // normal (upwards), in view coordinates
      const o = 12 * i;
      const ux = V[o + 3] - V[o], uy = V[o + 4] - V[o + 1], uz = V[o + 5] - V[o + 2];
      const vx = V[o + 9] - V[o], vy = V[o + 10] - V[o + 1], vz = V[o + 11] - V[o + 2];
      let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
      const nl = Math.hypot(nx, ny, nz) || 1; nx /= nl; ny /= nl; nz /= nl;
      if (nz < 0) { nx = -nx; ny = -ny; nz = -nz; }
      const n1 = ca * nx - sa * ny, n2 = sa * nx + ca * ny;
      const vr = n1, vu = n2 * sb + nz * cb, vc = -n2 * cb + nz * sb;      // right, up, towards the viewer
      const base = thin[i] ? BRASS : ALU;
      let f;
      if (vc < 0) f = 0.22;
      else {
        const dif = Math.max(0, vr * Lv[0] + vu * Lv[1] + vc * Lv[2]);
        const hx = Lv[0], hy = Lv[1], hz = Lv[2] + 1, hl = Math.hypot(hx, hy, hz);
        const spec = Math.pow(Math.max(0, (vr * hx + vu * hy + vc * hz) / hl), 24);
        f = 0.32 + 0.72 * dif;
        shade[i] = `rgb(${Math.min(255, base[0] * f + 90 * spec) | 0},${Math.min(255, base[1] * f + 90 * spec) | 0},${Math.min(255, base[2] * f + 90 * spec) | 0})`;
        continue;
      }
      shade[i] = `rgb(${base[0] * f | 0},${base[1] * f | 0},${base[2] * f | 0})`;
    }
    order.sort((p, q) => depth[p] - depth[q]);
    ctx.lineJoin = 'round'; ctx.lineWidth = Math.max(0.35, Math.min(0.9, scale * 0.04)); ctx.strokeStyle = 'rgba(16, 19, 28, 0.55)';
    for (let k = 0; k < n; k++) {
      const i = order[k];
      ctx.beginPath();
      ctx.moveTo(sx[4 * i], sy[4 * i]); ctx.lineTo(sx[4 * i + 1], sy[4 * i + 1]);
      ctx.lineTo(sx[4 * i + 2], sy[4 * i + 2]); ctx.lineTo(sx[4 * i + 3], sy[4 * i + 3]); ctx.closePath();
      ctx.fillStyle = shade[i]; ctx.fill(); ctx.stroke();
    }
    const lam = +lift.value;
    const ang = (r, s) => Math.acos((E[r][0] * E[s][0] + E[r][1] * E[s][1] + lam * lam) / (1 + lam * lam)) * 180 / Math.PI;
    const fat = ang(0, 1), thn = ang(0, 2);
    const acute = x => Math.min(x, 180 - x);
    liftV.textContent = lam.toFixed(2);
    status.innerHTML = `${n.toLocaleString('en-US').replace(/,/g, ' ')} panels. Acute angles: over fat tiles ${acute(fat).toFixed(1)}°, over thin tiles ${acute(thn).toFixed(1)}°` +
      (Math.abs(lam - 0.5) < 0.005 ? '. <strong>All panels are golden rhombi.</strong>' : '.');
  }

  let raf = 0;
  const request = () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; render(); }); };

  async function select(nm) {
    name = nm;
    btns.forEach(b => b.setAttribute('aria-pressed', b.dataset.v === nm ? 'true' : 'false'));
    status.textContent = 'Loading…';
    model = await load(nm);
    if (name !== nm) return;
    az = MODELS[nm].az; el = MODELS[nm].el; dirty = true; request();
  }
  btns.forEach(b => b.addEventListener('click', () => select(b.dataset.v)));
  lift.addEventListener('input', () => { dirty = true; request(); });
  let drag = null;
  canvas.addEventListener('pointerdown', ev => { drag = [ev.clientX, ev.clientY, az, el]; canvas.setPointerCapture(ev.pointerId); });
  canvas.addEventListener('pointermove', ev => {
    if (!drag) return;
    az = drag[2] - (ev.clientX - drag[0]) * 0.4;
    el = Math.max(8, Math.min(90, drag[3] + (ev.clientY - drag[1]) * 0.3));
    request();
  });
  canvas.addEventListener('pointerup', () => { drag = null; });
  canvas.tabIndex = 0;
  canvas.addEventListener('keydown', ev => {
    const m = { ArrowLeft: [-5, 0], ArrowRight: [5, 0], ArrowUp: [0, 4], ArrowDown: [0, -4] }[ev.key];
    if (m) { ev.preventDefault(); az += m[0]; el = Math.max(8, Math.min(90, el + m[1])); request(); }
  });
  window.addEventListener('resize', request);
  select('disc');
}
