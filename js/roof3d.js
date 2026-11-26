// Golden roofs: every corner K of a rhombus tiling is lifted to (sum K_k e_k, lambda sum K_k).  At lambda = 1/2
// every tile becomes a golden rhombus.  Perspective view drawn with WebGL and a depth buffer (painter's algorithm
// as a fallback), drag to turn.
// Lighting, computed in linear light and tone-mapped for the screen: a sun fixed in the world (so that light and
// shadow move as the roof is turned) whose cast shadows come from a shadow map; light from the sky, dimmed in the
// folds by ambient occlusion traced from the corners of every panel; a faint haze with distance.  The two metals
// are given the same brightness, so that brightness shows only light and shade and the tint shows the tile.
import { fitCanvas, E } from './tiling.js';

const MODELS = {
  disc: { file: 'data/roof_disc.json', el: 34, az: -62 },
  pyramid: { file: 'data/roof_pyramid.json', el: 24, az: -62 },
  staircase: { file: 'data/roof_staircase.json', el: 30, az: -62 },
};
// linear-light albedos of equal luminance: aluminium over fat tiles, brass over thin ones
const ALU = [0.50, 0.55, 0.62], BRASS = [0.66, 0.53, 0.33];
const SUN = [1.95, 1.86, 1.68], SKY = [0.33, 0.37, 0.45], GROUND = [0.07, 0.065, 0.06], HAZE = [0.011, 0.014, 0.026];
const EXPOSURE = 0.65, SUN_EL = 32 * Math.PI / 180;
const AO_RAYS = 24, AO_REACH = 2.5, SM_SIZE = 2048;

const dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const aces = x => Math.min(1, Math.max(0, x * (2.51 * x + 0.03) / (x * (2.43 * x + 0.59) + 0.14)));

export function initRoof() {
  const canvas = document.getElementById('roof-canvas');
  const lift = document.getElementById('roof-lift'), liftV = document.getElementById('roof-lift-v');
  const sunIn = document.getElementById('roof-sun');
  const status = document.getElementById('roof-status');
  const btns = [...document.querySelectorAll('#roof-model button')];
  const cache = {}, aoCache = {};
  let model = null, name = 'disc', az = -62, el = 34, dirty = true, lightDirty = true, geom = null, shade = null;
  let aoTimer = 0, zoom = 1, target = [0, 0, 0];      // the camera turns about target; zoom < 1 brings it closer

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
    const prev = geom && geom.model === model ? geom.ao : null;
    geom = { V, N, thin, n, rad, zr, model, lam, ao: null };
    const key = name + ':' + lam.toFixed(2);
    if (aoCache[key]) geom.ao = aoCache[key];
    else if (prev) {                    // while the lift is being moved: the old occlusion, renewed when it rests
      geom.ao = prev;
      clearTimeout(aoTimer);
      aoTimer = setTimeout(() => { if (geom && geom.ao === prev) { occlusion(); aoCache[key] = geom.ao; request(); } }, 160);
    } else { occlusion(); aoCache[key] = geom.ao; }
  }

  // A ray from P along d meets panel j (a parallelogram Q0 + a A + b B) within distance tmax?
  function hits(V, j, P0, P1, P2, d0, d1, d2, tmax) {
    const q = 12 * j;
    const A0 = V[q + 3] - V[q], A1 = V[q + 4] - V[q + 1], A2 = V[q + 5] - V[q + 2];
    const B0 = V[q + 9] - V[q], B1 = V[q + 10] - V[q + 1], B2 = V[q + 11] - V[q + 2];
    const R0 = P0 - V[q], R1 = P1 - V[q + 1], R2 = P2 - V[q + 2];
    const det = A0 * (B1 * -d2 - B2 * -d1) - B0 * (A1 * -d2 - A2 * -d1) + -d0 * (A1 * B2 - A2 * B1);
    if (Math.abs(det) < 1e-9) return false;
    const a = (R0 * (B1 * -d2 - B2 * -d1) - B0 * (R1 * -d2 - R2 * -d1) + -d0 * (R1 * B2 - R2 * B1)) / det;
    if (a <= 0 || a >= 1) return false;
    const b = (A0 * (R1 * -d2 - R2 * -d1) - R0 * (A1 * -d2 - A2 * -d1) + -d0 * (A1 * R2 - A2 * R1)) / det;
    if (b <= 0 || b >= 1) return false;
    const s = (A0 * (B1 * R2 - B2 * R1) - B0 * (A1 * R2 - A2 * R1) + R0 * (A1 * B2 - A2 * B1)) / det;
    return s > 1e-4 && s < tmax;
  }

  // ambient occlusion at the four corners of every panel: the share of AO_RAYS cosine-distributed rays that leave
  // the roof without meeting another panel within AO_REACH
  function occlusion() {
    const { V, N, n } = geom;
    const cx = new Float32Array(n), cy = new Float32Array(n), cz = new Float32Array(n), rf = new Float32Array(n);
    const cell = 2, bins = new Map();
    for (let i = 0; i < n; i++) {
      const o = 12 * i;
      cx[i] = (V[o] + V[o + 6]) / 2; cy[i] = (V[o + 1] + V[o + 7]) / 2; cz[i] = (V[o + 2] + V[o + 8]) / 2;
      let r = 0;
      for (let k = 0; k < 4; k++) r = Math.max(r, Math.hypot(V[o + 3 * k] - cx[i], V[o + 3 * k + 1] - cy[i], V[o + 3 * k + 2] - cz[i]));
      rf[i] = r;
      const key = Math.floor(cx[i] / cell) * 65536 + Math.floor(cy[i] / cell);
      let L = bins.get(key); if (!L) { L = []; bins.set(key, L); } L.push(i);
    }
    const loc = [];
    for (let k = 0; k < AO_RAYS; k++) {
      const u = (k + 0.5) / AO_RAYS, r = Math.sqrt(u), ph = k * 2.399963;
      loc.push([r * Math.cos(ph), r * Math.sin(ph), Math.sqrt(1 - u)]);
    }
    const D = new Float32Array(3 * AO_RAYS), AO = new Float32Array(4 * n), cand = [];
    const span = Math.ceil((AO_REACH + 2) / cell);
    for (let i = 0; i < n; i++) {
      const nx = N[3 * i], ny = N[3 * i + 1], nz = N[3 * i + 2];
      // tangent frame
      let tx = -ny, ty = nx, tz = 0;
      if (Math.abs(nz) > 0.999) { tx = 1; ty = 0; tz = 0; }
      const tl = Math.hypot(tx, ty, tz); tx /= tl; ty /= tl; tz /= tl;
      const bx = ny * tz - nz * ty, by = nz * tx - nx * tz, bz = nx * ty - ny * tx;
      for (let k = 0; k < AO_RAYS; k++) {
        const [p, q, r] = loc[k];
        D[3 * k] = p * tx + q * bx + r * nx; D[3 * k + 1] = p * ty + q * by + r * ny; D[3 * k + 2] = p * tz + q * bz + r * nz;
      }
      cand.length = 0;
      const gx = Math.floor(cx[i] / cell), gy = Math.floor(cy[i] / cell);
      for (let a = gx - span; a <= gx + span; a++) for (let b = gy - span; b <= gy + span; b++) {
        for (const j of bins.get(a * 65536 + b) || []) {
          if (j === i) continue;
          if (Math.hypot(cx[j] - cx[i], cy[j] - cy[i], cz[j] - cz[i]) < AO_REACH + rf[i] + rf[j]) cand.push(j);
        }
      }
      for (let k = 0; k < 4; k++) {
        const o = 12 * i + 3 * k;
        const P0 = V[o] + 0.04 * (cx[i] - V[o]) + 1e-3 * nx, P1 = V[o + 1] + 0.04 * (cy[i] - V[o + 1]) + 1e-3 * ny;
        const P2 = V[o + 2] + 0.04 * (cz[i] - V[o + 2]) + 1e-3 * nz;
        let free = 0;
        for (let m = 0; m < AO_RAYS; m++) {
          const d0 = D[3 * m], d1 = D[3 * m + 1], d2 = D[3 * m + 2];
          let blocked = false;
          for (const j of cand) {
            const ox = cx[j] - P0, oy = cy[j] - P1, oz = cz[j] - P2, tc = ox * d0 + oy * d1 + oz * d2;
            if (tc < -rf[j] || tc > AO_REACH + rf[j] || ox * ox + oy * oy + oz * oz - tc * tc > rf[j] * rf[j]) continue;
            if (hits(V, j, P0, P1, P2, d0, d1, d2, AO_REACH)) { blocked = true; break; }
          }
          if (!blocked) free++;
        }
        AO[4 * i + k] = free / AO_RAYS;
      }
    }
    geom.ao = AO;
  }

  function sunFrame() {
    const sa = +sunIn.value * Math.PI / 180;
    const S = [Math.cos(SUN_EL) * Math.cos(sa), Math.cos(SUN_EL) * Math.sin(sa), Math.sin(SUN_EL)];
    let U = [-S[1], S[0], 0]; const ul = Math.hypot(...U); U = U.map(x => x / ul);
    const W = [S[1] * U[2] - S[2] * U[1], S[2] * U[0] - S[0] * U[2], S[0] * U[1] - S[1] * U[0]];
    return { S, U, W };
  }

  // Without WebGL: direct sunlight on every panel, the cosine of incidence times the share of five sample points
  // that see the sun
  function light() {
    const { V, N, n } = geom, { S, U, W } = sunFrame();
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
    const direct = new Float32Array(n);
    const SAMPLES = [[0.5, 0.5], [0.2, 0.2], [0.8, 0.2], [0.8, 0.8], [0.2, 0.8]];
    for (let i = 0; i < n; i++) {
      const o = 12 * i, cosi = N[3 * i] * S[0] + N[3 * i + 1] * S[1] + N[3 * i + 2] * S[2];
      if (cosi <= 0) continue;
      let lit = 0;
      for (const [sa1, sb1] of SAMPLES) {
        const P = [0, 1, 2].map(k => V[o + k] + sa1 * (V[o + 3 + k] - V[o + k]) + sb1 * (V[o + 9 + k] - V[o + k]) + 1e-3 * N[3 * i + k]);
        const pt = dot3(P, S);
        const L = bins.get(Math.floor(dot3(P, U) / cell) * 65536 + Math.floor(dot3(P, W) / cell)) || [];
        let hit = false;
        for (const j of L) {
          if (j === i || tmax[j] <= pt + 1e-6) continue;
          if (hits(V, j, P[0], P[1], P[2], S[0], S[1], S[2], Infinity)) { hit = true; break; }
        }
        if (!hit) lit++;
      }
      direct[i] = cosi * lit / SAMPLES.length;
    }
    shade = { direct, S };
  }

  // ---- the camera: perspective from a distance of 3.4 times the size of the roof, or closer when zoomed ----
  function camera(w, h) {
    const a = az * Math.PI / 180, b = el * Math.PI / 180;
    const ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b);
    const Rw = [ca, -sa, 0], Uw = [sa * sb, ca * sb, cb], Cw = [-sa * cb, -ca * cb, sb];
    const { rad, zr } = geom, Rb = Math.hypot(rad, zr), dist = 3.4 * Rb;
    // framing from the cylinder around the roof, so that it does not change as the roof turns
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let k = 0; k < 72; k++) {
      const ph = k * Math.PI / 36;
      for (const z of [-zr, zr]) {
        const p = [rad * Math.cos(ph), rad * Math.sin(ph), z], zv = dist - dot3(p, Cw);
        const X = dot3(p, Rw) / zv, Y = dot3(p, Uw) / zv;
        x0 = Math.min(x0, X); x1 = Math.max(x1, X); y0 = Math.min(y0, Y); y1 = Math.max(y1, Y);
      }
    }
    const f = Math.min(0.94 * w / (x1 - x0), 0.9 * h / (y1 - y0)), d = dist * zoom;
    const eye = Cw.map((c, k) => target[k] + c * d);
    // the nearest and farthest corners, for the depth range
    const V = geom.V; let zn = Infinity, zf = 0;
    for (let i = 0; i < V.length; i += 3) {
      const zv = (eye[0] - V[i]) * Cw[0] + (eye[1] - V[i + 1]) * Cw[1] + (eye[2] - V[i + 2]) * Cw[2];
      zn = Math.min(zn, zv); zf = Math.max(zf, zv);
    }
    const far = zf + 1, near = Math.max(zn - 1, far / 400);
    return { Rw, Uw, Cw, dist: d, home: dist, Rb, f, xc: (x0 + x1) / 2, yc: (y0 + y1) / 2, eye, near, far, w, h };
  }
  // screen position (x, y) and distance along the view of a world point
  function toScreen(cam, x, y, z) {
    const ex = x - cam.eye[0], ey = y - cam.eye[1], ez = z - cam.eye[2], zv = -(ex * cam.Cw[0] + ey * cam.Cw[1] + ez * cam.Cw[2]);
    return [cam.w / 2 + cam.f * ((ex * cam.Rw[0] + ey * cam.Rw[1] + ez * cam.Rw[2]) / zv - cam.xc),
      cam.h / 2 - cam.f * ((ex * cam.Uw[0] + ey * cam.Uw[1] + ez * cam.Uw[2]) / zv - cam.yc), zv];
  }

  // ---- WebGL: a depth buffer decides what is in front, pixel by pixel; a shadow map decides what the sun sees ----
  let gl = null, glOK = null, P = {}, buf = {}, glGeom = null, glAO = null, sm = null, smDirty = true, deriv = false;
  function compile(vs, fs) {
    const sh = (type, src) => {
      const o = gl.createShader(type); gl.shaderSource(o, src); gl.compileShader(o);
      if (!gl.getShaderParameter(o, gl.COMPILE_STATUS)) console.warn(gl.getShaderInfoLog(o));
      return o;
    };
    const p = gl.createProgram();
    gl.attachShader(p, sh(gl.VERTEX_SHADER, vs)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) return null;
    const u = {}, a = {};
    for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const nm = gl.getActiveUniform(p, i).name; u[nm] = gl.getUniformLocation(p, nm); }
    for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_ATTRIBUTES); i++) { const nm = gl.getActiveAttrib(p, i).name; a[nm] = gl.getAttribLocation(p, nm); }
    return { p, u, a };
  }
  const PREC = '#ifdef GL_FRAGMENT_PRECISION_HIGH\nprecision highp float;\n#else\nprecision mediump float;\n#endif\n';
  function initGL() {
    gl = canvas.getContext('webgl', { antialias: true, alpha: true, premultipliedAlpha: false, preserveDrawingBuffer: true });
    if (!gl) return false;
    deriv = !!gl.getExtension('OES_standard_derivatives');
    P.shadow = compile(`
      attribute vec3 p; uniform vec3 S, Su, Sw; uniform vec4 Lb; uniform vec2 Ls; varying float d;
      void main() {
        float s = (dot(p, S) - Ls.x) / Ls.y;
        gl_Position = vec4((dot(p, Su) - Lb.x) / Lb.y, (dot(p, Sw) - Lb.z) / Lb.w, -s, 1.0); d = 0.5 - 0.5 * s;
      }`,
      PREC + `varying float d;
      void main() {
        vec4 e = fract(d * vec4(1.0, 255.0, 65025.0, 16581375.0));
        gl_FragColor = e - e.yzww * vec4(1.0 / 255.0, 1.0 / 255.0, 1.0 / 255.0, 0.0);
      }`);
    P.main = compile(`
      attribute vec3 p, nrm; attribute vec4 ao; attribute vec2 uv; attribute float kind;
      uniform vec3 Rw, Uw, Cw, eye; uniform vec4 Pj; uniform vec2 Zd;
      varying vec3 vp, vn; varying vec4 vao; varying vec2 vuv; varying float vk;
      void main() {
        vec3 e = p - eye; float zv = -dot(e, Cw);
        gl_Position = vec4(Pj.x * (dot(e, Rw) - Pj.z * zv), Pj.y * (dot(e, Uw) - Pj.w * zv), Zd.x * zv + Zd.y, zv);
        vp = p; vn = nrm; vao = ao; vuv = uv; vk = kind;
      }`,
      (deriv ? '#extension GL_OES_standard_derivatives : enable\n#define DERIV 1\n' : '') + PREC + `
      uniform sampler2D sm; uniform vec3 S, Su, Sw, eye, sunC, skyC, gndC, alu, brass, haze;
      uniform vec4 Lb; uniform vec2 Ls, hz; uniform float texel, useSM, exposure;
      varying vec3 vp, vn; varying vec4 vao; varying vec2 vuv; varying float vk;
      float depthAt(vec2 st) { return dot(texture2D(sm, st), vec4(1.0, 1.0 / 255.0, 1.0 / 65025.0, 1.0 / 16581375.0)); }
      float seen(vec2 st, float d) { return d <= depthAt(st) ? 1.0 : 0.0; }
      // bilinear comparison of the four nearest texels, so that the edge of a shadow is smooth
      float pcf(vec2 st, float d) {
        vec2 g = st / texel - 0.5, f = fract(g), b = (floor(g) + 0.5) * texel;
        return mix(mix(seen(b, d), seen(b + vec2(texel, 0.0), d), f.x), mix(seen(b + vec2(0.0, texel), d), seen(b + vec2(texel), d), f.x), f.y);
      }
      float sunSeen(vec3 n, float cosi) {
        if (useSM < 0.5) return 1.0;
        float tw = 2.0 * max(Lb.y, Lb.w) * texel;                     // one texel of the shadow map, in roof units
        vec3 q = vp + n * 1.5 * tw;
        float tn = sqrt(max(1.0 - cosi * cosi, 0.0)) / max(cosi, 0.15);
        float d = 0.5 - 0.5 * (dot(q, S) - Ls.x) / Ls.y - (0.5 + 2.5 * tn) * tw * 0.5 / Ls.y;
        vec2 st = vec2((dot(q, Su) - Lb.x) / Lb.y, (dot(q, Sw) - Lb.z) / Lb.w) * 0.5 + 0.5;
        float lit = 0.0;                                              // nine bilinear look-ups, one texel apart
        for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++) lit += pcf(st + vec2(float(i), float(j)) * texel, d);
        return lit / 9.0;
      }
      vec3 tone(vec3 x) { return clamp(x * (2.51 * x + 0.03) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0); }
      void main() {
        vec3 n = normalize(vn), V = normalize(eye - vp), alb = vk > 0.5 ? brass : alu, col;
        if (dot(n, V) < 0.0) col = alb * 0.02;                        // the underside of a panel at the rim
        else {
          float a = mix(mix(vao.x, vao.y, vuv.x), mix(vao.w, vao.z, vuv.x), vuv.y);
          float cosi = dot(n, S), sun = cosi > 0.0 ? cosi * sunSeen(n, cosi) : 0.0;
          vec3 sky = mix(gndC, skyC, 0.5 + 0.5 * n.z) * a;
          float spec = sun > 0.0 ? 0.06 * pow(max(dot(n, normalize(S + V)), 0.0), 40.0) * sun / cosi : 0.0;
          col = alb * (sunC * sun + sky) + sunC * spec;
        }
        // the seams between panels
      #ifdef DERIV
        vec2 px = min(vuv, 1.0 - vuv) / max(fwidth(vuv), vec2(1e-5));
        float seam = 1.0 - smoothstep(0.0, 0.8, min(px.x, px.y));
      #else
        vec2 e = min(vuv, 1.0 - vuv);
        float seam = 1.0 - smoothstep(0.0, 0.02, min(e.x, e.y));
      #endif
        col *= 1.0 - 0.5 * seam;
        col = mix(col, haze, 0.2 * smoothstep(hz.x, hz.y, length(eye - vp)));
        gl_FragColor = vec4(pow(tone(col * exposure), vec3(1.0 / 2.2)), 1.0);
      }`);
    if (!P.shadow || !P.main) return false;
    buf = { p: gl.createBuffer(), nrm: gl.createBuffer(), ao: gl.createBuffer(), uv: gl.createBuffer(), kind: gl.createBuffer() };
    // shadow map: depth seen from the sun, packed into the four bytes of a texel
    const maxT = Math.min(gl.getParameter(gl.MAX_TEXTURE_SIZE), gl.getParameter(gl.MAX_RENDERBUFFER_SIZE));
    const size = Math.min(+canvas.dataset.shadowmap || (maxT >= 8192 && window.innerWidth >= 900 ? 2 * SM_SIZE : SM_SIZE), maxT);
    const tex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, size, size, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.NEAREST], [gl.TEXTURE_MAG_FILTER, gl.NEAREST], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    const rb = gl.createRenderbuffer();
    gl.bindRenderbuffer(gl.RENDERBUFFER, rb); gl.renderbufferStorage(gl.RENDERBUFFER, gl.DEPTH_COMPONENT16, size, size);
    const fb = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, fb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.RENDERBUFFER, rb);
    sm = gl.checkFramebufferStatus(gl.FRAMEBUFFER) === gl.FRAMEBUFFER_COMPLETE ? { tex, fb, size } : null;
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    canvas.style.background = 'linear-gradient(#1e2433, #12151f)';
    return true;
  }
  function uploadGeometry() {
    const { V, N, thin, n } = geom;
    const p = new Float32Array(18 * n), nrm = new Float32Array(18 * n), uv = new Float32Array(12 * n), kind = new Float32Array(6 * n);
    const T = [0, 1, 2, 0, 2, 3], UV = [[0, 0], [1, 0], [1, 1], [0, 1]];
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < 6; k++) {
        const v = 6 * i + k;
        for (let c = 0; c < 3; c++) { p[3 * v + c] = V[12 * i + 3 * T[k] + c]; nrm[3 * v + c] = N[3 * i + c]; }
        uv[2 * v] = UV[T[k]][0]; uv[2 * v + 1] = UV[T[k]][1]; kind[v] = thin[i];
      }
    }
    for (const [k, a] of [['p', p], ['nrm', nrm], ['uv', uv], ['kind', kind]]) { gl.bindBuffer(gl.ARRAY_BUFFER, buf[k]); gl.bufferData(gl.ARRAY_BUFFER, a, gl.STATIC_DRAW); }
    glGeom = geom; glAO = null;
  }
  function uploadAO() {
    const { ao, n } = geom, a = new Float32Array(24 * n);
    for (let i = 0; i < n; i++) for (let k = 0; k < 6; k++) a.set(ao.subarray(4 * i, 4 * i + 4), 24 * i + 4 * k);
    gl.bindBuffer(gl.ARRAY_BUFFER, buf.ao); gl.bufferData(gl.ARRAY_BUFFER, a, gl.STATIC_DRAW);
    glAO = ao;
  }
  function attr(prog, nm, size) {
    const loc = prog.a[nm]; if (loc === undefined || loc < 0) return;
    gl.bindBuffer(gl.ARRAY_BUFFER, buf[nm]); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, size, gl.FLOAT, false, 0, 0);
  }
  // the box seen by the sun, fitted to the roof: centres and half-widths along U, W and S
  function lightBox() {
    const { S, U, W } = sunFrame(), V = geom.V, lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (let i = 0; i < V.length; i += 3) {
      const p = [V[i], V[i + 1], V[i + 2]], c = [dot3(p, U), dot3(p, W), dot3(p, S)];
      for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], c[k]); hi[k] = Math.max(hi[k], c[k]); }
    }
    const m = [0, 1, 2].map(k => [(lo[k] + hi[k]) / 2, (hi[k] - lo[k]) / 2 + 1]);
    return { Lb: [m[0][0], m[0][1], m[1][0], m[1][1]], Ls: m[2] };
  }
  let box = null;
  function renderShadowMap() {
    const { S, U, W } = sunFrame(), pr = P.shadow;
    box = lightBox();
    gl.bindFramebuffer(gl.FRAMEBUFFER, sm.fb);
    gl.viewport(0, 0, sm.size, sm.size);
    gl.clearColor(1, 1, 1, 1); gl.clearDepth(1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.useProgram(pr.p);
    gl.uniform3fv(pr.u.S, S); gl.uniform3fv(pr.u.Su, U); gl.uniform3fv(pr.u.Sw, W); gl.uniform4fv(pr.u.Lb, box.Lb); gl.uniform2fv(pr.u.Ls, box.Ls);
    for (const l of Object.values(P.main.a)) gl.disableVertexAttribArray(l);
    attr(pr, 'p', 3);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LESS);
    gl.drawArrays(gl.TRIANGLES, 0, 6 * geom.n);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    smDirty = false;
  }
  function renderGL(cam) {
    const { w, h } = cam, dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    canvas.style.width = w + 'px'; canvas.style.height = h + 'px';
    if (glGeom !== geom) { uploadGeometry(); smDirty = true; }
    if (glAO !== geom.ao) uploadAO();
    if (sm && smDirty) renderShadowMap();
    const { S, U, W } = sunFrame(), pr = P.main, u = pr.u;
    gl.viewport(0, 0, canvas.width, canvas.height);
    gl.clearColor(0, 0, 0, 0); gl.clearDepth(1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.useProgram(pr.p);
    gl.uniform3fv(u.Rw, cam.Rw); gl.uniform3fv(u.Uw, cam.Uw); gl.uniform3fv(u.Cw, cam.Cw);
    gl.uniform4f(u.Pj, 2 * cam.f / w, 2 * cam.f / h, cam.xc, cam.yc);
    const nr = cam.near, fr = cam.far;
    gl.uniform2f(u.Zd, (nr + fr) / (fr - nr), 2 * nr * fr / (nr - fr));
    gl.uniform3fv(u.S, S); gl.uniform3fv(u.Su, U); gl.uniform3fv(u.Sw, W); gl.uniform3fv(u.eye, cam.eye);
    gl.uniform3fv(u.sunC, SUN); gl.uniform3fv(u.skyC, SKY); gl.uniform3fv(u.gndC, GROUND);
    gl.uniform3fv(u.alu, ALU); gl.uniform3fv(u.brass, BRASS); gl.uniform3fv(u.haze, HAZE);
    if (box) { gl.uniform4fv(u.Lb, box.Lb); gl.uniform2fv(u.Ls, box.Ls); }
    gl.uniform1f(u.texel, sm ? 1 / sm.size : 0); gl.uniform1f(u.useSM, sm ? 1 : 0);
    gl.uniform1f(u.exposure, EXPOSURE); gl.uniform2f(u.hz, cam.dist - 0.6 * cam.Rb, cam.dist + cam.Rb);
    if (sm) { gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, sm.tex); gl.uniform1i(u.sm, 0); }
    attr(pr, 'p', 3); attr(pr, 'nrm', 3); attr(pr, 'ao', 4); attr(pr, 'uv', 2); attr(pr, 'kind', 1);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.drawArrays(gl.TRIANGLES, 0, 6 * geom.n);
  }

  // ---- fallback without WebGL: one colour per panel, panels sorted by distance and painted back to front ----
  function render2D(cam) {
    const { w, h } = cam, { ctx } = fitCanvas(canvas, w, h);
    const bg = ctx.createLinearGradient(0, 0, 0, h);
    bg.addColorStop(0, '#1e2433'); bg.addColorStop(1, '#12151f');
    ctx.fillStyle = bg; ctx.fillRect(0, 0, w, h);
    if (!shade || lightDirty) { light(); lightDirty = false; }
    const { V, N, thin, n, ao } = geom, { direct, S } = shade, { px, py, pz } = proj;
    const order = Uint32Array.from({ length: n }, (_, i) => i), depth = new Float32Array(n);
    for (let i = 0; i < n; i++) depth[i] = (pz[4 * i] + pz[4 * i + 1] + pz[4 * i + 2] + pz[4 * i + 3]) / 4;
    order.sort((p, q) => depth[q] - depth[p]);
    const hz0 = cam.dist - 0.6 * cam.Rb, hz1 = cam.dist + cam.Rb;
    ctx.lineJoin = 'round'; ctx.lineWidth = 0.6; ctx.strokeStyle = 'rgba(12, 14, 20, 0.35)';
    for (const i of order) {
      if (pz[4 * i] < cam.near || pz[4 * i + 1] < cam.near || pz[4 * i + 2] < cam.near || pz[4 * i + 3] < cam.near) continue;
      const o = 12 * i, c = [0, 1, 2].map(k => (V[o + k] + V[o + 6 + k]) / 2), nv = [N[3 * i], N[3 * i + 1], N[3 * i + 2]];
      const toEye = cam.eye.map((e, k) => e - c[k]), dl = Math.hypot(...toEye), Vv = toEye.map(x => x / dl);
      const alb = thin[i] ? BRASS : ALU, a = (ao[4 * i] + ao[4 * i + 1] + ao[4 * i + 2] + ao[4 * i + 3]) / 4;
      const H = S.map((s, k) => s + Vv[k]), hl = Math.hypot(...H);
      const cosi = dot3(nv, S), sun = direct[i];
      const spec = sun > 0 ? 0.06 * Math.pow(Math.max(0, dot3(nv, H) / hl), 40) * sun / cosi : 0;
      const t = 0.5 + 0.5 * nv[2], hzf = 0.2 * Math.min(1, Math.max(0, (dl - hz0) / (hz1 - hz0)));
      const rgb = [0, 1, 2].map(k => {
        let x = dot3(nv, Vv) < 0 ? alb[k] * 0.02 : alb[k] * (SUN[k] * sun + (GROUND[k] + t * (SKY[k] - GROUND[k])) * a) + SUN[k] * spec;
        x = x * (1 - hzf) + HAZE[k] * hzf;
        return Math.round(255 * Math.pow(aces(x * EXPOSURE), 1 / 2.2));
      });
      ctx.beginPath();
      ctx.moveTo(px[4 * i], py[4 * i]);
      for (let k = 1; k < 4; k++) ctx.lineTo(px[4 * i + k], py[4 * i + k]);
      ctx.closePath();
      ctx.fillStyle = `rgb(${rgb})`; ctx.fill(); ctx.stroke();
    }
  }

  function render() {
    if (!model) return;
    if (dirty) { build(); dirty = false; lightDirty = true; smDirty = true; }
    const w = canvas.parentElement.clientWidth, h = +canvas.dataset.height || (w < 640 ? 380 : 540);
    const { n, V } = geom, cam = camera(w, h);
    // screen positions and distances of the corners, for picking the panel under the pointer
    const px = new Float32Array(4 * n), py = new Float32Array(4 * n), pz = new Float32Array(4 * n);
    for (let i = 0; i < 4 * n; i++) [px[i], py[i], pz[i]] = toScreen(cam, V[3 * i], V[3 * i + 1], V[3 * i + 2]);
    proj = { px, py, pz, w, h, near: cam.near, cam };
    if (glOK === null) glOK = !window.__noWebGL && initGL();
    if (glOK) { if (lightDirty) { smDirty = true; lightDirty = false; } renderGL(cam); } else render2D(cam);
    const lam = +lift.value;
    const ang = (r, s) => Math.acos((E[r][0] * E[s][0] + E[r][1] * E[s][1] + lam * lam) / (1 + lam * lam)) * 180 / Math.PI;
    const fat = ang(0, 1), thn = ang(0, 2);
    const acute = x => Math.min(x, 180 - x);
    liftV.textContent = lam.toFixed(2);
    drawHighlight();
    status.innerHTML = `${n.toLocaleString('en-US').replace(/,/g, ' ')} panels. Acute angles: over fat tiles ${acute(fat).toFixed(1)}°, over thin tiles ${acute(thn).toFixed(1)}°` +
      (Math.abs(lam - 0.5) < 0.005 ? '. <strong>All panels are golden rhombi.</strong>' : '.');
  }

  // ---- the panel under the pointer, outlined in full on an overlay ----
  const overlay = document.getElementById('roof-overlay');
  let proj = null, picked = -1;
  let hitPoint = null;                  // the point of the roof under the pointer, found by pick
  function pick(x, y) {
    hitPoint = null;
    if (!proj) return -1;
    const { px, py, pz, near } = proj, V = geom.V;
    let best = -1, bd = Infinity;
    for (let i = 0; i < geom.n; i++) {
      const o = 4 * i;
      if (pz[o] < near || pz[o + 1] < near || pz[o + 2] < near || pz[o + 3] < near) continue;
      for (const [a, b, c] of [[o, o + 1, o + 2], [o, o + 2, o + 3]]) {
        const ux = px[b] - px[a], uy = py[b] - py[a], vx = px[c] - px[a], vy = py[c] - py[a];
        const det = ux * vy - uy * vx;
        if (Math.abs(det) < 1e-9) continue;
        const rx = x - px[a], ry = y - py[a];
        const s = (rx * vy - ry * vx) / det, t = (ux * ry - uy * rx) / det;
        if (s < 0 || t < 0 || s + t > 1) continue;
        const d = pz[a] + s * (pz[b] - pz[a]) + t * (pz[c] - pz[a]);
        if (d < bd) { bd = d; best = i; hitPoint = [0, 1, 2].map(k => V[3 * a + k] + s * (V[3 * b + k] - V[3 * a + k]) + t * (V[3 * c + k] - V[3 * a + k])); }
      }
    }
    return best;
  }
  function drawHighlight() {
    if (!overlay || !proj) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    overlay.width = Math.round(proj.w * dpr); overlay.height = Math.round(proj.h * dpr);
    overlay.style.width = proj.w + 'px'; overlay.style.height = proj.h + 'px';
    const g = overlay.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, proj.w, proj.h);
    if (picked < 0 || picked >= geom.n) return;
    const o = 4 * picked, { px, py } = proj;
    g.beginPath(); g.moveTo(px[o], py[o]);
    for (let k = 1; k < 4; k++) g.lineTo(px[o + k], py[o + k]);
    g.closePath();
    g.fillStyle = 'rgba(255, 240, 200, 0.28)'; g.fill();
    g.lineJoin = 'round'; g.lineWidth = 2.5; g.strokeStyle = '#fff3c4'; g.stroke();
  }
  canvas.addEventListener('pointermove', ev => {
    if (drag || pointers.size > 1) return;
    const r = canvas.getBoundingClientRect(), i = pick(ev.clientX - r.left, ev.clientY - r.top);
    if (i !== picked) { picked = i; drawHighlight(); }
  });
  canvas.addEventListener('pointerleave', () => { if (!drag && picked >= 0) { picked = -1; drawHighlight(); } });

  let raf = 0;
  const request = () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; render(); }); };

  async function select(nm) {
    name = nm;
    btns.forEach(b => b.setAttribute('aria-pressed', b.dataset.v === nm ? 'true' : 'false'));
    status.textContent = 'Loading…';
    model = await load(nm);
    if (name !== nm) return;
    az = MODELS[nm].az; el = MODELS[nm].el; zoom = 1; target = [0, 0, 0]; dirty = true; request();
  }
  btns.forEach(b => b.addEventListener('click', () => select(b.dataset.v)));
  lift.addEventListener('input', () => { dirty = true; request(); });
  sunIn.addEventListener('input', () => { lightDirty = true; request(); });
  // Going closer: the camera is scaled about the point under the pointer, which therefore stays where it is on
  // the screen.  Zoomed all the way out, the camera is back in its home position.
  function zoomBy(k, x, y) {
    if (!geom || !proj) return;
    const minZ = Math.min(1, 6 / proj.cam.home), z1 = Math.max(minZ, Math.min(1, zoom * k));
    if (z1 >= 0.999) { zoom = 1; target = [0, 0, 0]; request(); return; }
    pick(x, y);
    const P = hitPoint || target, f = z1 / zoom;
    target = target.map((t, i) => P[i] + (t - P[i]) * f);
    zoom = z1; picked = -1; request();
  }
  const pointers = new Map();
  let drag = null, pinch = null;
  const local = ev => { const r = canvas.getBoundingClientRect(); return [ev.clientX - r.left, ev.clientY - r.top]; };
  canvas.addEventListener('pointerdown', ev => {
    canvas.setPointerCapture(ev.pointerId);
    pointers.set(ev.pointerId, local(ev));
    if (pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      drag = null; pinch = Math.hypot(a[0] - b[0], a[1] - b[1]); picked = -1; drawHighlight();
      return;
    }
    drag = [ev.clientX, ev.clientY, az, el];
    const [x, y] = local(ev); picked = pick(x, y); drawHighlight();
  });
  canvas.addEventListener('pointermove', ev => {
    if (pointers.has(ev.pointerId)) pointers.set(ev.pointerId, local(ev));
    if (pinch && pointers.size === 2) {
      const [a, b] = [...pointers.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
      if (d > 0 && pinch > 0) zoomBy(pinch / d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2);
      pinch = d; return;
    }
    if (!drag) return;
    picked = -1;
    az = drag[2] - (ev.clientX - drag[0]) * 0.4;
    el = Math.max(8, Math.min(90, drag[3] + (ev.clientY - drag[1]) * 0.3));
    request();
  });
  const up = ev => { pointers.delete(ev.pointerId); if (pointers.size < 2) pinch = null; if (!pointers.size) drag = null; };
  canvas.addEventListener('pointerup', up); canvas.addEventListener('pointercancel', up);
  // the wheel zooms when the roof has been clicked, or with a pinch on a trackpad (which arrives with ctrlKey)
  canvas.addEventListener('wheel', ev => {
    if (!(ev.ctrlKey || document.activeElement === canvas)) return;
    ev.preventDefault();
    const [x, y] = local(ev);
    zoomBy(Math.exp(ev.deltaY * (ev.ctrlKey ? 0.01 : 0.0015)), x, y);
  }, { passive: false });
  canvas.addEventListener('dblclick', () => { zoom = 1; target = [0, 0, 0]; request(); });
  canvas.tabIndex = 0;
  canvas.addEventListener('keydown', ev => {
    const m = { ArrowLeft: [-5, 0], ArrowRight: [5, 0], ArrowUp: [0, 4], ArrowDown: [0, -4] }[ev.key];
    if (m) { ev.preventDefault(); az += m[0]; el = Math.max(8, Math.min(90, el + m[1])); request(); }
    const z = { '+': 0.8, '=': 0.8, '-': 1.25, '0': 0 }[ev.key];
    if (z === 0) { zoom = 1; target = [0, 0, 0]; request(); }
    else if (z && proj) { ev.preventDefault(); zoomBy(z, proj.w / 2, proj.h / 2); }
  });
  window.addEventListener('resize', request);
  select('disc');
}
