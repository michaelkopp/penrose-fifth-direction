// Golden roofs: every corner K of a rhombus tiling is lifted to (sum K_k e_k, lambda sum K_k).  At lambda = 1/2
// every tile becomes a golden rhombus.  Orthographic view, painter's algorithm, drag to turn.
// Lighting: a sun fixed in the world (so that light and shadow move as the roof is turned), light from the
// sky above, cast shadows found by tracing a ray from five points of every panel towards the sun, and a
// specular highlight on the metal.
import { fitCanvas, E } from './tiling.js';

const MODELS = {
  disc: { file: 'data/roof_disc.json', el: 34, az: -62 },
  pyramid: { file: 'data/roof_pyramid.json', el: 22, az: -62 },
  staircase: { file: 'data/roof_staircase.json', el: 30, az: -62 },
};
const ALU = [198, 204, 214], BRASS = [212, 165, 82];
const SUN_EL = 32 * Math.PI / 180;

export function initRoof() {
  const canvas = document.getElementById('roof-canvas');
  const lift = document.getElementById('roof-lift'), liftV = document.getElementById('roof-lift-v');
  const sunIn = document.getElementById('roof-sun');
  const status = document.getElementById('roof-status');
  const btns = [...document.querySelectorAll('#roof-model button')];
  const cache = {};
  let model = null, name = 'disc', az = -62, el = 34, dirty = true, lightDirty = true, geom = null, shade = null;

  async function load(n) {
    if (!cache[n]) cache[n] = window.ROOF_DATA ? Promise.resolve(window.ROOF_DATA[n]) : fetch(MODELS[n].file).then(r => r.json());
    return cache[n];
  }

  // corner positions and upward normals for the current lift
  function build() {
    const lam = +lift.value, t = model.tiles, n = t.length;
    const V = new Float32Array(12 * n), N = new Float32Array(3 * n), thin = new Uint8Array(n);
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
    for (let i = 0; i < n; i++) {
      const o = 12 * i;
      const ux = V[o + 3] - V[o], uy = V[o + 4] - V[o + 1], uz = V[o + 5] - V[o + 2];
      const vx = V[o + 9] - V[o], vy = V[o + 10] - V[o + 1], vz = V[o + 11] - V[o + 2];
      let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
      const nl = Math.hypot(nx, ny, nz) || 1; nx /= nl; ny /= nl; nz /= nl;
      if (nz < 0) { nx = -nx; ny = -ny; nz = -nz; }
      N.set([nx, ny, nz], 3 * i);
    }
    // large-scale normals: the panel normals averaged over a neighbourhood of radius 2.5, so that the shape of
    // the roof (a slope, a ridge, a turn of the ramp) shows through the fine pleats
    const cx = new Float32Array(n), cy = new Float32Array(n), cz = new Float32Array(n), bins = new Map(), R = 2.5;
    for (let i = 0; i < n; i++) {
      const o = 12 * i;
      cx[i] = (V[o] + V[o + 6]) / 2; cy[i] = (V[o + 1] + V[o + 7]) / 2; cz[i] = (V[o + 2] + V[o + 8]) / 2;
      const key = Math.floor(cx[i] / R) * 65536 + Math.floor(cy[i] / R);
      let L = bins.get(key); if (!L) { L = []; bins.set(key, L); } L.push(i);
    }
    const M = new Float32Array(3 * n);
    for (let i = 0; i < n; i++) {
      const gx = Math.floor(cx[i] / R), gy = Math.floor(cy[i] / R);
      let mx = 0, my = 0, mz = 0;
      for (let a = gx - 1; a <= gx + 1; a++) for (let b = gy - 1; b <= gy + 1; b++) {
        for (const j of bins.get(a * 65536 + b) || []) {
          if ((cx[j] - cx[i]) ** 2 + (cy[j] - cy[i]) ** 2 > R * R || Math.abs(cz[j] - cz[i]) > 2) continue;
          mx += N[3 * j]; my += N[3 * j + 1]; mz += N[3 * j + 2];
        }
      }
      const l = Math.hypot(mx, my, mz) || 1;
      M.set([mx / l, my / l, mz / l], 3 * i);
    }
    geom = { V, N, M, thin, n, rad, zr };
  }

  // direct sunlight on every panel: cosine of incidence times the share of five sample points that see the sun
  function light() {
    const { V, N, n } = geom;
    const sa = +sunIn.value * Math.PI / 180;
    const S = [Math.cos(SUN_EL) * Math.cos(sa), Math.cos(SUN_EL) * Math.sin(sa), Math.sin(SUN_EL)];
    // basis of the plane perpendicular to the sun; panels binned by their shadow on it
    let U = [-S[1], S[0], 0]; const ul = Math.hypot(...U); U = U.map(x => x / ul);
    const W = [S[1] * U[2] - S[2] * U[1], S[2] * U[0] - S[0] * U[2], S[0] * U[1] - S[1] * U[0]];
    const dot = (o, A) => V[o] * A[0] + V[o + 1] * A[1] + V[o + 2] * A[2];
    const cell = 1.0, bins = new Map(), tmax = new Float32Array(n);
    for (let j = 0; j < n; j++) {
      let u0 = Infinity, u1 = -Infinity, w0 = Infinity, w1 = -Infinity, tm = -Infinity;
      for (let k = 0; k < 4; k++) {
        const o = 12 * j + 3 * k, u = dot(o, U), w = dot(o, W);
        u0 = Math.min(u0, u); u1 = Math.max(u1, u); w0 = Math.min(w0, w); w1 = Math.max(w1, w); tm = Math.max(tm, dot(o, S));
      }
      tmax[j] = tm;
      for (let a = Math.floor(u0 / cell); a <= Math.floor(u1 / cell); a++) {
        for (let b = Math.floor(w0 / cell); b <= Math.floor(w1 / cell); b++) {
          const key = a * 65536 + b; let L = bins.get(key); if (!L) { L = []; bins.set(key, L); } L.push(j);
        }
      }
    }
    const direct = new Float32Array(n), macro = new Float32Array(n), M = geom.M;
    const P = [0, 0, 0];
    const SAMPLES = [[0.5, 0.5], [0.2, 0.2], [0.8, 0.2], [0.8, 0.8], [0.2, 0.8]];
    for (let i = 0; i < n; i++) {
      const o = 12 * i, cosi = N[3 * i] * S[0] + N[3 * i + 1] * S[1] + N[3 * i + 2] * S[2];
      const cosm = Math.max(0, M[3 * i] * S[0] + M[3 * i + 1] * S[1] + M[3 * i + 2] * S[2]);
      if (cosi <= 0) { direct[i] = 0; continue; }
      let lit = 0;
      for (const [sa1, sb1] of SAMPLES) {
        for (let k = 0; k < 3; k++) {
          P[k] = V[o + k] + sa1 * (V[o + 3 + k] - V[o + k]) + sb1 * (V[o + 9 + k] - V[o + k]) + 1e-3 * N[3 * i + k];
        }
        const pu = P[0] * U[0] + P[1] * U[1] + P[2] * U[2], pw = P[0] * W[0] + P[1] * W[1] + P[2] * W[2];
        const pt = P[0] * S[0] + P[1] * S[1] + P[2] * S[2];
        const L = bins.get(Math.floor(pu / cell) * 65536 + Math.floor(pw / cell)) || [];
        let hit = false;
        for (const j of L) {
          if (j === i || tmax[j] <= pt + 1e-6) continue;
          // P + s S = Q0 + a A + b B
          const q = 12 * j;
          const A0 = V[q + 3] - V[q], A1 = V[q + 4] - V[q + 1], A2 = V[q + 5] - V[q + 2];
          const B0 = V[q + 9] - V[q], B1 = V[q + 10] - V[q + 1], B2 = V[q + 11] - V[q + 2];
          const R0 = P[0] - V[q], R1 = P[1] - V[q + 1], R2 = P[2] - V[q + 2];
          // columns A, B, -S
          const det = A0 * (B1 * -S[2] - B2 * -S[1]) - B0 * (A1 * -S[2] - A2 * -S[1]) + -S[0] * (A1 * B2 - A2 * B1);
          if (Math.abs(det) < 1e-9) continue;
          const da = R0 * (B1 * -S[2] - B2 * -S[1]) - B0 * (R1 * -S[2] - R2 * -S[1]) + -S[0] * (R1 * B2 - R2 * B1);
          const db = A0 * (R1 * -S[2] - R2 * -S[1]) - R0 * (A1 * -S[2] - A2 * -S[1]) + -S[0] * (A1 * R2 - A2 * R1);
          const ds = A0 * (B1 * R2 - B2 * R1) - B0 * (A1 * R2 - A2 * R1) + R0 * (A1 * B2 - A2 * B1);
          const a = da / det, b = db / det, s = ds / det;
          if (a > 0 && a < 1 && b > 0 && b < 1 && s > 1e-4) { hit = true; break; }
        }
        if (!hit) lit++;
      }
      direct[i] = cosi * lit / SAMPLES.length;
      macro[i] = cosm * lit / SAMPLES.length;
    }
    shade = { direct, macro, S };
  }

  function render() {
    if (!model) return;
    if (dirty) { build(); dirty = false; lightDirty = true; }
    if (lightDirty) { light(); lightDirty = false; }
    const W = canvas.parentElement.clientWidth, H = W < 640 ? 380 : 540;
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    const bg = ctx.createLinearGradient(0, 0, 0, h);
    bg.addColorStop(0, '#1e2433'); bg.addColorStop(1, '#12151f');
    ctx.fillStyle = bg; ctx.fillRect(0, 0, w, h);
    const { V, N, thin, n, rad, zr } = geom, { direct, macro, S } = shade;
    const a = az * Math.PI / 180, b = el * Math.PI / 180;
    const ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b);
    const scale = Math.min(0.94 * w / (2 * rad), 0.9 * h / (2 * rad * sb + 2 * zr * cb));
    // direction towards the viewer in world coordinates, and the half vector for the highlight
    const C = [-sa * cb, -ca * cb, sb];
    let Hv = [S[0] + C[0], S[1] + C[1], S[2] + C[2]]; const hl = Math.hypot(...Hv); Hv = Hv.map(x => x / hl);
    const sx = new Float32Array(4 * n), sy = new Float32Array(4 * n), depth = new Float32Array(n), order = new Uint32Array(n);
    const fill = new Array(n);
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
      const nx = N[3 * i], ny = N[3 * i + 1], nz = N[3 * i + 2];
      const base = thin[i] ? BRASS : ALU;
      if (nx * C[0] + ny * C[1] + nz * C[2] < 0) {          // seen from below
        fill[i] = `rgb(${base[0] * 0.16 | 0},${base[1] * 0.16 | 0},${base[2] * 0.18 | 0})`;
        continue;
      }
      const sky = 0.5 + 0.5 * nz;                            // light from the sky above
      const f = 0.22 * sky + 0.45 * direct[i] + 0.62 * macro[i];
      const spec = direct[i] > 0 ? Math.pow(Math.max(0, nx * Hv[0] + ny * Hv[1] + nz * Hv[2]), 40) * (direct[i] > 0.05 ? 1 : 0) : 0;
      const add = 95 * spec;
      fill[i] = `rgb(${Math.min(255, base[0] * f + add) | 0},${Math.min(255, base[1] * f + add) | 0},${Math.min(255, base[2] * f + add) | 0})`;
    }
    order.sort((p, q) => depth[p] - depth[q]);
    ctx.lineJoin = 'round'; ctx.lineWidth = Math.max(0.3, Math.min(0.8, scale * 0.035)); ctx.strokeStyle = 'rgba(12, 14, 20, 0.45)';
    for (let k = 0; k < n; k++) {
      const i = order[k];
      ctx.beginPath();
      ctx.moveTo(sx[4 * i], sy[4 * i]); ctx.lineTo(sx[4 * i + 1], sy[4 * i + 1]);
      ctx.lineTo(sx[4 * i + 2], sy[4 * i + 2]); ctx.lineTo(sx[4 * i + 3], sy[4 * i + 3]); ctx.closePath();
      ctx.fillStyle = fill[i]; ctx.fill(); ctx.stroke();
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
  sunIn.addEventListener('input', () => { lightDirty = true; request(); });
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
