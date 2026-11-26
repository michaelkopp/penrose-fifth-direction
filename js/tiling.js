// Rhombus tilings dual to pentagrids with a common shift (de Bruijn's construction).
//
// Family k consists of the curves f_k(x) = n, n an integer, of
//     f_k(x) = x . (e_k + G) + gamma_k + c(5x/2) / 5,
// with e_k = (cos 2 pi k/5, sin 2 pi k/5), sum gamma_k = 0, G = g/2 for a linear ramp c = g . X and c(X) a
// field on the plane of the tiling (X = 5x/2).  The crossing of line n_r of family r with line n_s of family s
// is the rhombus with corners sum_k K_k e_k, where K_k = floor(f_k) for k != r, s and K_r, K_s = n_r - 1 or n_r,
// n_s - 1 or n_s.  c = 0 everywhere gives the Penrose tiling; a constant c the generalised Penrose tiling
// with offset sum c.

export const TAU = (1 + Math.sqrt(5)) / 2;
export const E = [0, 1, 2, 3, 4].map(k => [Math.cos(2 * Math.PI * k / 5), Math.sin(2 * Math.PI * k / 5)]);

// The 62 vertex stars of the Penrose tilings, as bit masks of edge directions (bit 2k: +e_k, bit 2k+1: -e_k).
export const PENROSE_STARS = new Set([25, 38, 69, 81, 85, 100, 138, 152, 162, 170, 262, 273, 276, 277, 324, 325,
  337, 340, 341, 343, 349, 358, 373, 375, 386, 400, 406, 409, 410, 422, 469, 471, 477, 521, 546, 552, 554, 577,
  601, 608, 613, 614, 617, 648, 650, 665, 674, 680, 682, 683, 686, 698, 699, 746, 747, 750, 853, 861, 885, 938,
  942, 954]);

// Grey value g (0 white, 1 black) -> offset sum c, from the measured tone curve (share of tiles with a
// non-Penrose vertex star at a corner, 0.898 g), at g = 0, 0.01, ..., 1.
export const GREY_TO_C = [0.0, 0.00259, 0.00519, 0.00778, 0.01034, 0.01266, 0.01498, 0.0173, 0.01962, 0.0216,
  0.02351, 0.02542, 0.02733, 0.02924, 0.03144, 0.03384, 0.03623, 0.03863, 0.04102, 0.04342, 0.04582, 0.04821,
  0.05068, 0.05338, 0.05608, 0.05877, 0.06147, 0.06417, 0.06687, 0.06956, 0.07226, 0.07496, 0.07766, 0.08035,
  0.08305, 0.08575, 0.08844, 0.09114, 0.09384, 0.09654, 0.09923, 0.10211, 0.10505, 0.10799, 0.11093, 0.11388,
  0.11682, 0.11976, 0.1227, 0.12565, 0.12859, 0.13153, 0.13447, 0.13741, 0.14036, 0.1433, 0.14624, 0.14918,
  0.15256, 0.1561, 0.15964, 0.16318, 0.16672, 0.17026, 0.1738, 0.17734, 0.18088, 0.18442, 0.18796, 0.1915,
  0.19504, 0.19858, 0.20258, 0.2069, 0.21123, 0.21555, 0.21987, 0.22419, 0.22851, 0.23283, 0.23716, 0.24148,
  0.2458, 0.25018, 0.2567, 0.26322, 0.26974, 0.27625, 0.28277, 0.28929, 0.29581, 0.30323, 0.31229, 0.32135,
  0.33041, 0.33947, 0.34853, 0.36525, 0.38345, 0.40417, 0.45];

export function greyToC(g) {
  const t = Math.min(1, Math.max(0, g)) * 100, i = Math.min(99, Math.floor(t)), f = t - i;
  return GREY_TO_C[i] * (1 - f) + GREY_TO_C[i + 1] * f;
}

// A fixed generic choice of offsets with sum zero; GAMMA_SYM gives the five-fold symmetric Penrose tiling.
export const GAMMA = [0.2134, -0.3871, 0.0457, 0.3312, -0.2032];
export const GAMMA_SYM = [0.2, 0.2, 0.2, 0.2, 0.2];

// ---------- fields of c on the plane of the tiling ----------

// c sampled on a grid: values[iy * nx + ix] at (X0 + ix h, Y0 + iy h), smoothed with a Gaussian of width sigma.
export class GridField {
  constructor(values, nx, ny, X0, Y0, h, sigma) {
    const v = gaussian(values, nx, ny, sigma / h);
    const gx = new Float32Array(nx * ny), gy = new Float32Array(nx * ny);
    for (let iy = 0; iy < ny; iy++) {
      for (let ix = 0; ix < nx; ix++) {
        const i = iy * nx + ix;
        const xl = ix > 0 ? ix - 1 : ix, xr = ix < nx - 1 ? ix + 1 : ix;
        const yl = iy > 0 ? iy - 1 : iy, yr = iy < ny - 1 ? iy + 1 : iy;
        gx[i] = (v[iy * nx + xr] - v[iy * nx + xl]) / ((xr - xl) * h || 1);
        gy[i] = (v[yr * nx + ix] - v[yl * nx + ix]) / ((yr - yl) * h || 1);
      }
    }
    let cmin = Infinity, cmax = -Infinity, gmax = 0;
    for (let i = 0; i < v.length; i++) {
      cmin = Math.min(cmin, v[i]); cmax = Math.max(cmax, v[i]);
      gmax = Math.max(gmax, Math.hypot(gx[i], gy[i]));
    }
    Object.assign(this, { v, gx, gy, nx, ny, X0, Y0, h, cmin, cmax, gmax });
  }
  // out[0] = c, out[1] = dc/dX, out[2] = dc/dY
  sample(X, Y, out) {
    const { nx, ny } = this;
    let fx = (X - this.X0) / this.h, fy = (Y - this.Y0) / this.h;
    fx = Math.min(nx - 1.000001, Math.max(0, fx)); fy = Math.min(ny - 1.000001, Math.max(0, fy));
    const ix = Math.floor(fx), iy = Math.floor(fy), ax = fx - ix, ay = fy - iy;
    const i00 = iy * nx + ix, i01 = i00 + 1, i10 = i00 + nx, i11 = i10 + 1;
    const w00 = (1 - ax) * (1 - ay), w01 = ax * (1 - ay), w10 = (1 - ax) * ay, w11 = ax * ay;
    out[0] = w00 * this.v[i00] + w01 * this.v[i01] + w10 * this.v[i10] + w11 * this.v[i11];
    out[1] = w00 * this.gx[i00] + w01 * this.gx[i01] + w10 * this.gx[i10] + w11 * this.gx[i11];
    out[2] = w00 * this.gy[i00] + w01 * this.gy[i01] + w10 * this.gy[i10] + w11 * this.gy[i11];
  }
}

function gaussian(a, nx, ny, s) {
  let out = Float32Array.from(a);
  if (s <= 0.01) return out;
  const r = Math.ceil(4 * s), k = [];
  let sum = 0;
  for (let i = -r; i <= r; i++) { const w = Math.exp(-0.5 * (i / s) ** 2); k.push(w); sum += w; }
  for (let i = 0; i < k.length; i++) k[i] /= sum;
  const tmp = new Float32Array(nx * ny);
  for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {
    let acc = 0;
    for (let j = -r; j <= r; j++) acc += k[j + r] * out[y * nx + Math.min(nx - 1, Math.max(0, x + j))];
    tmp[y * nx + x] = acc;
  }
  for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {
    let acc = 0;
    for (let j = -r; j <= r; j++) acc += k[j + r] * tmp[Math.min(ny - 1, Math.max(0, y + j)) * nx + x];
    out[y * nx + x] = acc;
  }
  return out;
}

// ---------- the dual tiling ----------

// opt: box {x0, x1, y0, y1} in tiling coordinates; gamma; c (constant part of the offset sum, default 0);
// ramp [gx, gy] (c rises by g . X); field (GridField or null).
// Returns {n, base: Int32Array(5n), rs: Uint8Array(2n), thin: Uint8Array(n), flipped: Uint8Array(n), cx, cy}.
export function dual(opt) {
  const gamma = opt.gamma || GAMMA, c0 = opt.c || 0, field = opt.field || null;
  const G = opt.ramp ? [opt.ramp[0] / 2, opt.ramp[1] / 2] : [0, 0];
  const N = E.map(e => [e[0] + G[0], e[1] + G[1]]);
  const b = opt.box, gx0 = b.x0 / 2.5, gx1 = b.x1 / 2.5, gy0 = b.y0 / 2.5, gy1 = b.y1 / 2.5;
  const lo = field ? Math.min(0, field.cmin) / 5 : 0, hi = field ? Math.max(0, field.cmax) / 5 : 0;
  const corners = [[gx0, gy0], [gx1, gy0], [gx0, gy1], [gx1, gy1]];
  const base = [], rs = [], thin = [], flipped = [], px = [], py = [];
  const out = [0, 0, 0];
  const K = [0, 0, 0, 0, 0];
  for (let r = 0; r < 5; r++) {
    for (let s = r + 1; s < 5; s++) {
      const fr = corners.map(p => p[0] * N[r][0] + p[1] * N[r][1] + gamma[r] + c0 / 5);
      const fs = corners.map(p => p[0] * N[s][0] + p[1] * N[s][1] + gamma[s] + c0 / 5);
      const nr0 = Math.floor(Math.min(...fr) + lo) - 1, nr1 = Math.ceil(Math.max(...fr) + hi) + 1;
      const ns0 = Math.floor(Math.min(...fs) + lo) - 1, ns1 = Math.ceil(Math.max(...fs) + hi) + 1;
      const det0 = N[r][0] * N[s][1] - N[r][1] * N[s][0];
      const isThin = (s - r === 2 || s - r === 3) ? 1 : 0;
      const sign0 = Math.sign(E[r][0] * E[s][1] - E[r][1] * E[s][0]);
      for (let nr = nr0; nr <= nr1; nr++) {
        for (let ns = ns0; ns <= ns1; ns++) {
          const dm = field ? (lo + hi) / 2 : 0;
          const ar = nr - gamma[r] - c0 / 5 - dm, as = ns - gamma[s] - c0 / 5 - dm;
          let x = (ar * N[s][1] - as * N[r][1]) / det0, y = (as * N[r][0] - ar * N[s][0]) / det0;
          if (x < gx0 - 1 || x > gx1 + 1 || y < gy0 - 1 || y > gy1 + 1) continue;
          let jdet = det0;
          if (field) {
            let ok = false;
            for (let it = 0; it < 25; it++) {
              field.sample(2.5 * x, 2.5 * y, out);
              const d = out[0] / 5, dx = out[1] / 2, dy = out[2] / 2;
              const Fr = x * N[r][0] + y * N[r][1] + gamma[r] + c0 / 5 + d - nr;
              const Fs = x * N[s][0] + y * N[s][1] + gamma[s] + c0 / 5 + d - ns;
              const a11 = N[r][0] + dx, a12 = N[r][1] + dy, a21 = N[s][0] + dx, a22 = N[s][1] + dy;
              jdet = a11 * a22 - a12 * a21;
              const ux = (Fr * a22 - Fs * a12) / jdet, uy = (a11 * Fs - a21 * Fr) / jdet;
              x -= ux; y -= uy;
              if (Math.abs(ux) + Math.abs(uy) < 1e-11) { ok = true; break; }
            }
            if (!ok) continue;
          }
          if (x < gx0 || x > gx1 || y < gy0 || y > gy1) continue;
          let d = 0;
          if (field) { field.sample(2.5 * x, 2.5 * y, out); d = out[0] / 5; }
          for (let k = 0; k < 5; k++) K[k] = Math.floor(x * N[k][0] + y * N[k][1] + gamma[k] + c0 / 5 + d);
          K[r] = nr; K[s] = ns;
          base.push(K[0] - (r === 0) - (s === 0), K[1] - (r === 1) - (s === 1), K[2] - (r === 2) - (s === 2),
            K[3] - (r === 3) - (s === 3), K[4] - (r === 4) - (s === 4));
          rs.push(r, s); thin.push(isThin); flipped.push(Math.sign(jdet) !== sign0 ? 1 : 0);
          px.push(2.5 * x); py.push(2.5 * y);
        }
      }
    }
  }
  return { n: thin.length, base: Int32Array.from(base), rs: Uint8Array.from(rs), thin: Uint8Array.from(thin),
    flipped: Uint8Array.from(flipped), gx: Float32Array.from(px), gy: Float32Array.from(py) };
}

// ---------- vertex stars ----------

// Key of a lattice point (|K_k| < 512); 'mod b' identifies K with K + (1,1,1,1,1).
export function vkey(a, b, c, d, e) {
  return ((((a + 512) * 1024 + b + 512) * 1024 + c + 512) * 1024 + d + 512) * 1024 + e + 512;
}

// Corner j (0..3) of tile i: base, base + u_r, base + u_r + u_s, base + u_s.
export function corner(T, i, j, out) {
  const o = 5 * i, r = T.rs[2 * i], s = T.rs[2 * i + 1];
  for (let k = 0; k < 5; k++) out[k] = T.base[o + k];
  if (j === 1 || j === 2) out[r] += 1;
  if (j === 2 || j === 3) out[s] += 1;
  return out;
}

// Edge directions at each corner: at corner j the two edges point along these directions (bit index).
function cornerDirs(r, s) {
  return [[2 * r, 2 * s], [2 * r + 1, 2 * s], [2 * s + 1, 2 * r + 1], [2 * r, 2 * s + 1]];
}

// Vertex masks of all corners; ink[i] = 1 if tile i has a corner whose star is not a Penrose vertex star.
export function stars(T) {
  const masks = new Map(), q = [0, 0, 0, 0, 0];
  const keys = new Float64Array(4 * T.n);
  for (let i = 0; i < T.n; i++) {
    const cd = cornerDirs(T.rs[2 * i], T.rs[2 * i + 1]);
    for (let j = 0; j < 4; j++) {
      corner(T, i, j, q);
      const k = vkey(q[0], q[1], q[2], q[3], q[4]);
      keys[4 * i + j] = k;
      masks.set(k, (masks.get(k) || 0) | (1 << cd[j][0]) | (1 << cd[j][1]));
    }
  }
  const ink = new Uint8Array(T.n);
  for (let i = 0; i < T.n; i++) {
    for (let j = 0; j < 4; j++) if (!PENROSE_STARS.has(masks.get(keys[4 * i + j]))) { ink[i] = 1; break; }
  }
  return { masks, keys, ink };
}

export function popcount(m) { let c = 0; while (m) { c += m & 1; m >>= 1; } return c; }

// ---------- geometry and drawing ----------

// Corner positions in the plane of the tiling: Float32Array(8n), x0, y0, ..., x3, y3 for each tile.
export function positions(T) {
  const P = new Float32Array(8 * T.n);
  for (let i = 0; i < T.n; i++) {
    const o = 5 * i, r = T.rs[2 * i], s = T.rs[2 * i + 1];
    let x = 0, y = 0;
    for (let k = 0; k < 5; k++) { x += T.base[o + k] * E[k][0]; y += T.base[o + k] * E[k][1]; }
    const ax = E[r][0], ay = E[r][1], bx = E[s][0], by = E[s][1];
    P.set([x, y, x + ax, y + ay, x + ax + bx, y + ay + by, x + bx, y + by], 8 * i);
  }
  return P;
}

// view: {scale (px per edge length), ox, oy (canvas px of the tiling origin)}; colour(i) -> CSS colour or null.
// Each tile is its own small path: one path with tens of thousands of subpaths is very slow to rasterise.
// stroke = {colour, width} draws the edges afterwards (an opaque colour, since every edge is drawn twice).
export function draw(ctx, T, P, view, colour, stroke, only) {
  const { scale, ox, oy } = view;
  let last = null;
  const cols = new Array(T.n);
  for (let i = 0; i < T.n; i++) {
    if (only && !only(i)) continue;
    const col = colour(i);
    cols[i] = col;
    if (!col) continue;
    if (col !== last) { ctx.fillStyle = col; last = col; }
    const o = 8 * i;
    ctx.beginPath();
    ctx.moveTo(ox + P[o] * scale, oy - P[o + 1] * scale);
    ctx.lineTo(ox + P[o + 2] * scale, oy - P[o + 3] * scale);
    ctx.lineTo(ox + P[o + 4] * scale, oy - P[o + 5] * scale);
    ctx.lineTo(ox + P[o + 6] * scale, oy - P[o + 7] * scale);
    ctx.closePath(); ctx.fill();
  }
  if (!stroke || !(stroke.width > 0)) return;
  ctx.strokeStyle = stroke.colour; ctx.lineWidth = stroke.width; ctx.lineJoin = 'miter';
  for (let i = 0; i < T.n; i++) {
    if (!cols[i]) continue;
    const o = 8 * i;
    ctx.beginPath();
    ctx.moveTo(ox + P[o] * scale, oy - P[o + 1] * scale);
    ctx.lineTo(ox + P[o + 2] * scale, oy - P[o + 3] * scale);
    ctx.lineTo(ox + P[o + 4] * scale, oy - P[o + 5] * scale);
    ctx.lineTo(ox + P[o + 6] * scale, oy - P[o + 7] * scale);
    ctx.closePath(); ctx.stroke();
  }
}

// Palettes, keyed by (ink, thin): the ink rendering marks tiles with a non-Penrose vertex star at a corner.
export const INK = { '00': '#f6f1e7', '01': '#d3dae9', '10': '#2c3858', '11': '#121a30' };
export const PLAIN = { '00': '#f6f1e7', '01': '#23408e', '10': '#f6f1e7', '11': '#23408e' };

// Canvas helper: size the backing store to the CSS size times devicePixelRatio; returns {ctx, w, h} in CSS px.
export function fitCanvas(canvas, cssW, cssH) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
  canvas.width = Math.round(cssW * dpr); canvas.height = Math.round(cssH * dpr);
  canvas.style.width = cssW + 'px'; canvas.style.height = cssH + 'px';
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: cssW, h: cssH, dpr };
}

export function prefersReducedMotion() {
  return window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
}
