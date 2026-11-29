// Glass spheres over a glowing tiling.  The roof of the five-fold Penrose tiling gives off light (Wieringa's roof
// of golden rhombi, the painter's roof or the 6-triangle roof: every rhombus folded along its short diagonal into a
// ridge); above it the same tiling, lifted along the fifth direction b = (1,1,1,1,1), is clear except over the
// complete decagons, where it closes into glass spheres (the decagon folded onto a sphere) or rhombic icosahedra.
// A last floor, Pentasia, is a kite-dart tiling with every tile folded into two equilateral triangles, under glass
// icosahedra over its Suns.  Light: the glow of the floor and of a glowing copy of it (or a diffuse reflector)
// above, gathered once at every corner; the glass dims what lies behind it by exp(-sigma s) over the path s through
// it.  Without WebGL a simpler drawing on a 2D canvas.
export function initGlass() {
  const DATA = window.ROOF_DATA && window.ROOF_DATA.glass;
  if (!DATA) return;
  const root = document.getElementById('glass-viewer');
  const E = [0, 1, 2, 3, 4].map(k => [Math.cos(2 * Math.PI * k / 5), Math.sin(2 * Math.PI * k / 5)]);
  const dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

  // ---------------- the glow of the floor ----------------
  const GRADS = {
    red: { r: [4.6, 32, 230, 232], c: [[1, 0.97, 0.92], [0.85, 0.05, 0.03], [0.85, 0.05, 0.03], [0.85, 0.05, 0.03]] },
    sunset: { r: [3.5, 12.5, 24, 39], c: [[1, 0.97, 0.9], [1, 0.72, 0.1], [0.88, 0.1, 0.04], [0.22, 0.1, 0.55]] },
  };
  const GLOW_L = [5.0, 4.9, 4.6];                              // radiance of the central sphere when it glows fully
  const glowNow = () => +document.getElementById('gs-glow').value / 100;
  const frostNow = () => +document.getElementById('gs-frost').value / 100;
  const milkNow = () => +document.getElementById('gs-milk').value / 100;
  const MILK_MAX = 0.6;                                       // albedo of fully milky glass
  // Light from the glowing sphere of radius tau at a point p with normal n: what a matte surface receives from it
  // (the cosine law over the disc it covers in the sky), relative to the sphere's own brightness.
  function ballLight(p, n, cc, wrap = 0) {          // wrap > 0: light that also reaches faces turned partly away (frosted glass)
    const t = [cc[0] - p[0], cc[1] - p[1], cc[2] - p[2]], d = Math.hypot(...t), s = Math.min(1, 1.618 / d);
    return s * s * Math.max(0, ((t[0] * n[0] + t[1] * n[1] + t[2] * n[2]) / d + wrap) / (1 + wrap));
  }
  // The glossy reflection of the sphere: the share of a reflection lobe of width w (radians) about the mirrored ray
  // rd that the sphere covers.  A sharp mirror for w -> 0.
  function ballLobe(p, rd, cc, w) {
    const t = [cc[0] - p[0], cc[1] - p[1], cc[2] - p[2]], d = Math.hypot(...t), a = Math.asin(Math.min(1, 1.618 / d));
    const th = Math.acos(Math.max(-1, Math.min(1, (t[0] * rd[0] + t[1] * rd[1] + t[2] * rd[2]) / d)));
    return a * a / (a * a + w * w) * Math.exp(-th * th / (a * a + w * w));
  }
  const GI = 1.6, FALL = 60, LAMP = 18, TRANS = 0.6, FLOOR_MEAN = 1 - TRANS + TRANS * 0.55;
  let grad = GRADS.sunset, upMode = 'copy', shape = 'ball';
  let roof = 'wieringa';                                      // the glowing floor: Wieringa's roof, a corner roof, or Pentasia
  const RIDGE = 0.15;                                         // corner roofs: corners raised by 2 RIDGE or lowered by RIDGE
  const sstep = (a, b, x) => { const t = Math.min(1, Math.max(0, (x - a) / (b - a))); return t * t * (3 - 2 * t); };
  function emission(x, y) {
    const r = Math.hypot(x, y), f = GI / (1 + r * r / (FALL * FALL));
    let c = grad.c[0];
    for (let i = 0; i < 3; i++) { const t = sstep(grad.r[i], grad.r[i + 1], r); c = c.map((v, k) => v + (grad.c[i + 1][k] - v) * t); }
    return c.map(v => v * f);
  }

  // ---------------- Pentasia: kites and darts, every one folded into two equilateral triangles ----------------
  // The kite-dart tiling grows from a Sun by deflation (Lang & Hayes, Mathematical Intelligencer 2013, eq. 6 without
  // heights, composed over the intermediate rhomb tiling); long edges phi, short edges 1.  Every kite and every dart is
  // folded along the line joining its two side corners, which stays level, into two equilateral triangles of side
  // sqrt(phi + 2): a kite's nose lies 1 above its side corners and its tail phi below them, a dart's nose 1 below its
  // side corners and its inner corner phi above them.  All kites have one shape in space, all darts another, and with
  // these shapes the heights fit together everywhere (Conway's Pentasia).  Five kites around a common nose (a Sun)
  // carry the upper half of an icosahedron.
  const PHI = (1 + Math.sqrt(5)) / 2;
  let PENTASIA = null;
  function pentasia() {
    if (PENTASIA) return PENTASIA;
    const lin = (p, a, q, b) => [a * p[0] + b * q[0], a * p[1] + b * q[1]];
    // half-tiles: [0, nose, side, tail] (half-kite) or [1, nose, tip, inner corner] (half-dart)
    let T = [];
    for (let k = 0; k < 5; k++) for (const sg of [1, -1]) {
      const a = 2 * Math.PI * k / 5, b = a + sg * Math.PI / 5;
      T.push([0, [0, 0], [PHI * Math.cos(b), PHI * Math.sin(b)], [PHI * Math.cos(a), PHI * Math.sin(a)]]);
    }
    for (let n = 0; n < 8; n++) {                                  // an even number: a Sun stays in the centre
      const out = [];
      for (const [t, A, B, C] of T) {
        if (t === 0) {
          const w = lin(C, 1 / PHI, A, 1 / PHI ** 2), v = lin(B, 1 / PHI ** 2, A, 1 / PHI);
          out.push([0, B, C, w], [0, B, v, w], [1, A, w, v]);
        } else {
          const v = lin(A, 1 / PHI ** 2, B, 1 / PHI);
          out.push([0, A, v, C], [1, B, C, v]);
        }
      }
      T = out.map(([t, A, B, C]) => [t, A.map(x => x * PHI), B.map(x => x * PHI), C.map(x => x * PHI)]);
    }
    const R = 42.5, vk = p => Math.round(p[0] * 1e5) + ',' + Math.round(p[1] * 1e5);
    const idx = new Map(), V = [];
    const vid = p => { const k = vk(p); let i = idx.get(k); if (i === undefined) { i = V.length; idx.set(k, i); V.push([p[0], p[1], NaN]); } return i; };
    const halves = new Map(), tiles = [];
    for (const h of T) {
      const k = h[0] + ':' + vk(h[1]) + ':' + vk(h[3]), o = halves.get(k);
      if (!o) { halves.set(k, h); continue; }
      if ([h[1], h[2], h[3], o[2]].some(p => Math.hypot(p[0], p[1]) >= R)) continue;
      tiles.push({ dart: h[0] === 1, N: vid(h[1]), S: vid(h[2]), X: vid(h[3]), S2: vid(o[2]) });
    }
    // heights: from the centre outwards, every tile fixing its corners relative to its side corners
    const rel = V.map(() => []);
    const link = (a, b, d) => { rel[a].push([b, d]); rel[b].push([a, -d]); };
    for (const q of tiles) {
      const dn = q.dart ? -1 : 1, dx = q.dart ? PHI : -PHI;
      link(q.S, q.S2, 0); link(q.S, q.N, dn); link(q.S, q.X, dx);
    }
    const root = vid([0, 0]); V[root][2] = 0;
    const queue = [root];
    for (let i = 0; i < queue.length; i++) for (const [b, d] of rel[queue[i]]) if (isNaN(V[b][2])) { V[b][2] = V[queue[i]][2] + d; queue.push(b); }
    // the Suns: noses of five kites, with their rims (side corners and tails alternating, by angle)
    const byNose = new Map();
    for (const q of tiles) if (!q.dart) { if (!byNose.has(q.N)) byNose.set(q.N, []); byNose.get(q.N).push(q); }
    const suns = [];
    for (const [nose, qs] of byNose) {
      if (qs.length !== 5) continue;
      const c = V[nose], ang = i => Math.atan2(V[i][1] - c[1], V[i][0] - c[0]);
      const side = [...new Set(qs.flatMap(q => [q.S, q.S2]))], tail = qs.map(q => q.X);
      const rim = side.concat(tail).sort((a, b) => ang(a) - ang(b));
      if (side.indexOf(rim[0]) < 0) rim.push(rim.shift());
      suns.push({ nose, rim, r: Math.hypot(c[0], c[1]) });
    }
    PENTASIA = { V, tiles, suns };
    return PENTASIA;
  }

  // ---------------- geometry: the floor and the icosahedra in the upper plane ----------------
  function buildScene(P) {
    if (P.roof === 'pentasia') return finishScene(pentasiaScene(P));
    const lam = 0.5, t = DATA.tiles, n = t.length, key = K => K.join(',');
    const pos = K => [K[0] * E[0][0] + K[1] * E[1][0] + K[2] * E[2][0] + K[3] * E[3][0] + K[4] * E[4][0],
      K[0] * E[0][1] + K[1] * E[1][1] + K[2] * E[2][1] + K[3] * E[3][1] + K[4] * E[4][1], lam * (K[0] + K[1] + K[2] + K[3] + K[4])];
    // The corner roofs.  Every corner is raised or lowered by the kind of corner it is, that is by the angles of the
    // tiles that meet there (in units of 36 degrees: 2 and 3 at the sharp and blunt corners of a fat rhombus, 1 and 4 at
    // those of a thin one).  Where the blunt angles of two fat rhombi and one thin rhombus meet (3 3 4) the corner goes
    // up by 2 RIDGE, where the sharp angle of a fat rhombus meets the blunt angles of two thin ones (2 4 4) it goes down
    // by RIDGE, and all other corners stay.  Every rhombus then folds along its short diagonal into a ridge, as on the
    // spheres.  The painter's roof starts from Wieringa's roof and needs eleven shapes of triangle; every decagon on a
    // peak of Wieringa's roof becomes a convex dome, like the top of a sphere, and the spheres keep their places.  The
    // six-triangle roof is level: every corner starts from the height of its plane, and the triangles come in six
    // shapes; over it the spheres sit with their equators in the upper plane.
    const corner = P.roof === 'six' || P.roof === 'painter';
    const xyKey = K => { const p = pos(K); return Math.round(p[0] * 1e4) + ',' + Math.round(p[1] * 1e4); };
    let level = null, sigMin = Infinity;
    const plane0 = () => 0.5 * sigMin + 0.75;                 // the mean height of the floor of Wieringa's roof
    const posR = K => {
      const p = pos(K);
      if (!corner) return p;
      if (P.roof === 'six') {
        const m = Math.round((K.reduce((x, y) => x + y, 0) - sigMin - 1.5) / 5);   // 0 for the floor, P.steps above
        p[2] = plane0() + 5 * lam * m;
      }
      p[2] += RIDGE * (level.get(xyKey(K)) ?? 0);
      return p;
    };
    // A rhombus of the floor as drawn: one quad, or (corner roofs) two triangles that meet along the short diagonal,
    // each listed from the corner opposite that diagonal.  Every face gets corners of its own.
    const cut = (Ks, V) => {
      const [a, b, , d] = Ks, r = b.findIndex((x, k) => x !== a[k]), s = d.findIndex((x, k) => x !== a[k]);
      const acute = E[r][0] * E[s][0] + E[r][1] * E[s][1] > 0;    // acute corner at a: the short diagonal is b-d
      const T = acute ? [[0, 1, 3], [2, 3, 1]] : [[1, 2, 0], [3, 0, 2]];
      return T.map(t => t.map(i => V[i].slice()));
    };
    const faces = Ks => {
      const V = Ks.map(posR);
      if (!corner) return [{ v: V, tri: false }];
      return cut(Ks, V).map(v => ({ v, tri: true }));
    };
    const add = (K, ...ks) => { const L = K.slice(); for (const k of ks) L[k]++; return L; };
    const sub = (K, ...ks) => { const L = K.slice(); for (const k of ks) L[k]--; return L; };
    const tiles = new Set(), floor = [];
    let zsum = 0;
    for (let i = 0; i < n; i++) {
      const q = t[i], r = q[5], s = q[6], K0 = q.slice(0, 5);
      tiles.add(key(K0) + ':' + Math.min(r, s) + ':' + Math.max(r, s));
      floor.push({ K: [K0, add(K0, r), add(K0, r, s), add(K0, s)], kind: 0 });
      zsum += pos(K0)[2];
    }
    const zf = zsum / n;
    if (corner) {
      // the kind of every corner: the angles that meet there, in units of 36 degrees
      const ang = new Map();
      for (const Q of floor) {
        const [a, b, , d] = Q.K, r = b.findIndex((x, k) => x !== a[k]), s = d.findIndex((x, k) => x !== a[k]);
        const unit = E[r][0] * E[s][0] + E[r][1] * E[s][1] > 0 ? [2, 3, 2, 3] : [4, 1, 4, 1];
        Q.K.forEach((K, i) => { const k = xyKey(K); if (!ang.has(k)) ang.set(k, []); ang.get(k).push(unit[i]); });
        sigMin = Math.min(sigMin, a.reduce((x, y) => x + y, 0));
      }
      level = new Map();
      for (const [k, L] of ang) {
        if (L.reduce((x, y) => x + y, 0) !== 10) continue;     // corners on the rim of the disc stay
        const st = L.slice().sort().join('');
        level.set(k, st === '334' ? 2 : st === '244' ? -1 : 0);
      }
    }
    // over the level six-triangle roof every sphere sits with its equator in the upper plane
    const lift = D => P.roof !== 'six' ? 0 : plane0() + 5 * lam * P.steps - (pos(D.bottom.map(x => x + P.steps))[2] + 2.5 * lam);
    const posAt = D => { const dz = lift(D); return dz ? (K => { const p = pos(K); p[2] += dz; return p; }) : pos; };
    const has = (K, j, k) => tiles.has(key(K) + ':' + Math.min(j, k) + ':' + Math.max(j, k));
    const seen = new Set(), decagons = [];
    for (const Q of floor) for (const K of Q.K) {
      const k0 = key(K); if (seen.has(k0)) continue; seen.add(k0);
      const pit = [0, 1, 2, 3, 4].every(k => has(K, k, (k + 1) % 5) && has(add(K, k), (k + 4) % 5, (k + 1) % 5));
      const peak = [0, 1, 2, 3, 4].every(k => has(sub(K, k, (k + 1) % 5), k, (k + 1) % 5) && has(sub(K, k, (k + 4) % 5, (k + 1) % 5), (k + 4) % 5, (k + 1) % 5));
      if (pit || peak) { const p = pos(K); decagons.push({ K, pit, r: Math.hypot(p[0], p[1]), bottom: pit ? K : K.map(x => x - 1) }); }
    }
    const A3 = E.map(e => [e[0], e[1], lam]);
    const icosahedron = B => {
      const F = [];
      for (let j = 0; j < 5; j++) for (let k = j + 1; k < 5; k++) {
        const nrm = cross(A3[j], A3[k]);
        for (const sg of [1, -1]) {
          const base = B.slice();
          for (let i = 0; i < 5; i++) if (i !== j && i !== k && sg * dot3(A3[i], nrm) > 0) base[i]++;
          F.push([base, add(base, j), add(base, j, k), add(base, k)]);
        }
      }
      return F;
    };
    // The sphere: the decagon of the tiling, each rhombus folded along a diagonal into two triangles (the fat ones
    // along the short diagonal, which gives the inner pentagon, the thin ones along the short diagonal, which
    // continues the five spokes), its corners raised onto a sphere of radius tau around the centre of the
    // rhombic icosahedron.  The upper half is the decagon of the tiling below, the lower half the same decagon
    // turned by 36 degrees; together they are the convex hull of the 22 corners.  Seen from above, the sphere shows
    // exactly the tiles beneath it.
    const TAU = (1 + Math.sqrt(5)) / 2;
    const ball = D => {
      const B = D.bottom.map(x => x + P.steps), c = pos(B); c[2] += 2.5 * lam + lift(D);
      const half = (phi, sg) => {
        const I = [0, 1, 2, 3, 4].map(k => [Math.cos(phi + 2 * Math.PI * k / 5), Math.sin(phi + 2 * Math.PI * k / 5)]);
        const sum = (...v) => [v.reduce((a, p) => a + p[0], 0), v.reduce((a, p) => a + p[1], 0)];
        const up = p => { const h = TAU * TAU - p[0] * p[0] - p[1] * p[1]; return [c[0] + p[0], c[1] + p[1], c[2] + (h < 1e-9 ? 0 : sg * Math.sqrt(h))]; };
        const F = [];
        for (let k = 0; k < 5; k++) {
          const k1 = (k + 1) % 5, km = (k + 4) % 5, fk = sum(I[k], I[k1]), fm = sum(I[k], I[km]), tk = sum(I[k], I[km], I[k1]);
          F.push([[0, 0], I[k], I[k1]], [I[k], fk, I[k1]], [I[k], fm, tk], [I[k], tk, fk]);
        }
        return F.map(t => t.map(up));
      };
      const phi = D.pit ? 0 : Math.PI / 5;                            // the inner corners of the decagon of the tiling
      return { c, top: half(phi, 1), bottom: half(phi + Math.PI / 5, -1) };
    };
    // The glass of roof tiles is made of the roof itself: the decagon of the upper plane, as the roof has it, and its
    // point reflection in the centre of the rhombic icosahedron, the two halves sharing the rim of the roof's decagon
    // (where a rim corner of the painter's roof is raised or lowered, the reflected half takes its height from the
    // roof).  Over Wieringa's roof this is the rhombic icosahedron of golden rhombi.  Over the painter's roof it is
    // convex only where the decagon lies at a peak of Wieringa's roof; over the pits, whose tiles are creased upwards
    // into the solid, no glass is drawn.  The level roof has no decagon that closes into a solid and carries none.
    const sumK = K => K.reduce((x, y) => x + y, 0);
    const glass = D => {
      const B = D.bottom.map(x => x + P.steps), F = icosahedron(B), at = posAt(D);
      if (P.shape === 'rhombic' || !corner) return F.map(Q => Q.map(at));
      if (P.roof === 'six') return null;
      const s0 = sumK(B), c = pos(B); c[2] += 2.5 * lam;
      const own = K => { const m = sumK(K) - s0; return D.pit ? m <= 3 : m >= 2; };     // the half in the roof, rim included
      const at3 = K => {
        if (own(K)) return posR(K);
        const p = posR(K.map((x, k) => 2 * B[k] + 1 - x));                      // the mirror image in the roof's half
        return [2 * c[0] - p[0], 2 * c[1] - p[1], 2 * c[2] - p[2]];
      };
      const T = F.flatMap(Q => cut(Q, Q.map(at3)));
      // convex: no corner outside the plane of any face
      const V = T.flat(), m = [0, 1, 2].map(k => V.reduce((a, p) => a + p[k], 0) / V.length);
      for (const [a, b, d] of T) {
        let n = cross(b.map((x, k) => x - a[k]), d.map((x, k) => x - a[k])); const l = Math.hypot(...n); n = n.map(x => x / l);
        if (dot3(n, m.map((x, k) => x - a[k])) > 0) n = n.map(x => -x);
        if (V.some(p => dot3(n, p.map((x, k) => x - a[k])) > 1e-9)) return null;
      }
      return T;
    };
    const quads = [], spheres = [];
    for (const Q of floor) for (const F of faces(Q.K)) quads.push({ v: F.v, kind: 0, tri: F.tri });
    const nFloor = quads.length;
    for (const D of decagons.filter(D => D.r < P.rmax).sort((a, b) => a.r - b.r)) {
      const sph = { quads: [], centre: D.r < 0.1 };                   // the central sphere: clear, or glowing white
      let faces;
      if (P.shape === 'ball') { const b = ball(D); sph.c = b.c; faces = b.top.concat(b.bottom); }
      else if (!(faces = glass(D))) continue;                             // roof tiles that do not close into a convex solid
      for (const v of faces) { const Q = { v, kind: 1, tri: v.length === 3, sphere: sph }; quads.push(Q); sph.quads.push(Q); }
      spheres.push(sph);
    }
    const wire = [];
    for (const D of decagons.filter(D => D.r < 0.1)) {
      if (P.shape === 'ball') { const b = ball(D); wire.push(...b.top, ...b.bottom); }   // the whole solid: the glowing
      else wire.push(...(glass(D) || []));                               // sphere hides the lines behind it
    }
    const upper = floor.flatMap(Q => faces(Q.K.map(K => K.map(x => x + P.steps))).map(F => F.v));
    return finishScene({ quads, spheres, wire, upper, nFloor, zf });
  }
  // Pentasia as the floor, the same surface raised as the upper plane, and over every complete Sun in reach an
  // icosahedron: the upper half is the Sun's own cap (nose, side corners, tails), the lower half the same cap turned by
  // 36 degrees and upside down.  The upper plane hangs a little higher than over the rhombi, so that the icosahedra
  // clear the caps of the floor below them.
  function pentasiaScene(P) {
    const { V, tiles, suns } = pentasia(), lift = 2.5 * P.steps + 2.5;
    const at = (i, dz = 0) => [V[i][0], V[i][1], V[i][2] + dz];
    const quads = [], spheres = [], wire = [], upper = [];
    for (const q of tiles) for (const o of [q.N, q.X]) quads.push({ v: [at(o), at(q.S), at(q.S2)], kind: 0, tri: true });
    const nFloor = quads.length;
    const rmax = P.rmax >= 39 ? Infinity : P.rmax;
    for (const S of suns.filter(S => S.r < rmax).sort((a, b) => a.r - b.r)) {
      const o = S.rim.map(i => at(i, lift)), top = at(S.nose, lift), h = o[0][2];
      const bot = [top[0], top[1], h - PHI - 1], cap = [], under = [];
      for (let k = 0; k < 10; k += 2) {
        const a = o[k], b = o[k + 1], c = o[(k + 2) % 10], d = o[(k + 3) % 10];
        cap.push([top, a, c], [a, b, c]);
        under.push([b, c, d], [bot, d, b]);
      }
      const sph = { quads: [], centre: S.r < 0.1, c: [top[0], top[1], h - PHI / 2] };
      for (const v of cap.concat(under)) { const Q = { v: v.map(p => p.slice()), kind: 1, tri: true, sphere: sph }; quads.push(Q); sph.quads.push(Q); }
      spheres.push(sph);
      if (sph.centre) wire.push(...cap.concat(under).map(v => v.map(p => p.slice())));   // hidden behind the glow, if any
    }
    for (const q of tiles) upper.push([q.N, q.S, q.X, q.S2].map(i => at(i, lift)));
    const zf = tiles.reduce((s, q) => s + V[q.S][2], 0) / tiles.length;
    return { quads, spheres, wire, upper, nFloor, zf, icosahedra: true };
  }
  function finishScene(sc) {
    const { quads, spheres, wire, upper, zf } = sc;
    for (const Q of quads) for (const p of Q.v) p[2] -= zf;
    for (const W of wire.concat(upper)) for (const p of W) p[2] -= zf;
    for (const S of spheres) { if (S.c) { S.c[2] -= zf; continue; } const P3 = S.quads.flatMap(R => R.v); S.c = [0, 1, 2].map(k => P3.reduce((s, p) => s + p[k], 0) / P3.length); }
    for (const Q of quads) {
      const a = Q.v[0], b = Q.v[1], d = Q.tri ? Q.v[2] : Q.v[3], A = b.map((x, k) => x - a[k]), B = d.map((x, k) => x - a[k]);
      let N = cross(A, B); const l = Math.hypot(...N); N = N.map(x => x / l);
      Q.cen = [0, 1, 2].map(k => Q.tri ? (Q.v[0][k] + Q.v[1][k] + Q.v[2][k]) / 3 : (Q.v[0][k] + Q.v[2][k]) / 2);
      if (Q.kind === 0 ? N[2] < 0 : dot3(N, Q.cen.map((x, k) => x - Q.sphere.c[k])) < 0) N = N.map(x => -x);
      Q.N = N; Q.A = A; Q.B = B;
      Q.rad = Math.max(...Q.v.map(p => Math.hypot(p[0] - Q.cen[0], p[1] - Q.cen[1], p[2] - Q.cen[2])));
      Q.irr = Q.v.map(() => [0, 0, 0]);
    }
    let R = 0, zTop = 0, zLow = 0;
    for (const Q of quads) {
      if (!Q.kind) R = Math.max(R, Math.hypot(Q.cen[0], Q.cen[1]));
      for (const p of Q.v) { zTop = Math.max(zTop, p[2]); zLow = Math.min(zLow, p[2]); }
    }
    // Pentasia is a landscape: the light above is lifted clear of it, and the view takes in its whole height
    return { quads, spheres, wire, upper, R, nFloor: sc.nFloor, icosahedra: !!sc.icosahedra, ceilLift: sc.icosahedra ? zTop : 0, zSpan: Math.max(zTop, -zLow) };
  }

  // ---------------- light: the reflector, then one bounce gathered at every corner ----------------
  function upperLight(scene, mode, z) {
    if (mode === 'off') return null;
    if (mode === 'copy') return { z, copy: true, k: FLOOR_MEAN, half: 1.6 * scene.R };
    return ceiling(scene, z, 0.8);
  }
  function ceiling(scene, z, rho, n = 48) {
    const R = scene.R, half = 1.6 * R, L = new Float32Array(3 * n * n), fs = [], m = 70, dA = (2 * R / m) ** 2;
    for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
      const x = -R + (i + 0.5) * 2 * R / m, y = -R + (j + 0.5) * 2 * R / m;
      if (Math.hypot(x, y) < R) fs.push([x, y, emission(x, y).map(v => v * FLOOR_MEAN)]);
    }
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
      const X = -half + i * 2 * half / (n - 1), Y = -half + j * 2 * half / (n - 1), Ev = [0, 0, 0];
      for (const [x, y, em] of fs) { const d2 = (X - x) ** 2 + (Y - y) ** 2 + z * z, w = z * z / (d2 * d2) * dA; Ev[0] += em[0] * w; Ev[1] += em[1] * w; Ev[2] += em[2] * w; }
      for (let c = 0; c < 3; c++) L[3 * (j * n + i) + c] = rho * Ev[c] / Math.PI;
    }
    return { z, half, n, L };
  }
  // The light gathered at the corners of every face (one bounce), as a function of plain data, so that it can run in
  // several workers at once.  Its source text is handed to each worker.
  function lightCore() {
    const cell = 2, reach = 7, SKY = [0.012, 0.014, 0.02];
    let quads, R, C, grad, GI, FALL, glow, GLOW_L, bins, stamp, rayId = 0, dirsGlass, dirsFloor;
    const sstep = (a, b, x) => { const t = Math.min(1, Math.max(0, (x - a) / (b - a))); return t * t * (3 - 2 * t); };
    function emission(x, y) {
      const r = Math.hypot(x, y), f = GI / (1 + r * r / (FALL * FALL));
      let c = grad.c[0];
      for (let i = 0; i < 3; i++) { const t = sstep(grad.r[i], grad.r[i + 1], r); c = c.map((v, k) => v + (grad.c[i + 1][k] - v) * t); }
      return c.map(v => v * f);
    }
    const fan = NR => { const D = []; for (let k = 0; k < NR; k++) { const u = (k + 0.5) / NR, r = Math.sqrt(u), ph = k * 2.399963; D.push([r * Math.cos(ph), r * Math.sin(ph), Math.sqrt(1 - u)]); } return D; };
    function setParams(p) {
      ({ C, grad, GI, FALL, glow, GLOW_L } = p);
      for (const Q of quads) Q.em = Q.v.map(v => Q.kind === 0 ? emission(v[0], v[1]) : [0, 0, 0]);
    }
    function setup(geom) {
      ({ quads, R } = geom);
      bins = new Map();
      quads.forEach((Q, i) => {
        let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
        for (const p of Q.v) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); }
        for (let a = Math.floor(x0 / cell); a <= Math.floor(x1 / cell); a++) for (let b = Math.floor(y0 / cell); b <= Math.floor(y1 / cell); b++) {
          const k = a * 65536 + b; let L = bins.get(k); if (!L) { L = []; bins.set(k, L); } L.push(i);
        }
      });
      stamp = new Int32Array(quads.length).fill(-1);
      dirsGlass = fan(32); dirsFloor = fan(10);
    }
    function trace(Pt, d, self) {
      let best = Infinity, hit = -1, hu = 0, hv = 0, tC = Infinity;
      rayId++;
      for (let s = 0; s <= reach; s += cell * 0.4) {
        const L = bins.get(Math.floor((Pt[0] + s * d[0]) / cell) * 65536 + Math.floor((Pt[1] + s * d[1]) / cell));
        if (L) for (const j of L) {
          if (j === self || stamp[j] === rayId) continue;
          stamp[j] = rayId;
          const Q = quads[j], o0 = Q.cen[0] - Pt[0], o1 = Q.cen[1] - Pt[1], o2 = Q.cen[2] - Pt[2], tc = o0 * d[0] + o1 * d[1] + o2 * d[2];
          if (tc < -Q.rad || o0 * o0 + o1 * o1 + o2 * o2 - tc * tc > Q.rad * Q.rad) continue;
          const A = Q.A, B = Q.B, R0 = Pt[0] - Q.v[0][0], R1 = Pt[1] - Q.v[0][1], R2 = Pt[2] - Q.v[0][2], d0 = -d[0], d1 = -d[1], d2 = -d[2];
          const det = A[0] * (B[1] * d2 - B[2] * d1) - B[0] * (A[1] * d2 - A[2] * d1) + d0 * (A[1] * B[2] - A[2] * B[1]);
          if (Math.abs(det) < 1e-12) continue;
          const a = (R0 * (B[1] * d2 - B[2] * d1) - B[0] * (R1 * d2 - R2 * d1) + d0 * (R1 * B[2] - R2 * B[1])) / det;
          if (a < 0 || a > 1) continue;
          const b = (A[0] * (R1 * d2 - R2 * d1) - R0 * (A[1] * d2 - A[2] * d1) + d0 * (A[1] * R2 - A[2] * R1)) / det;
          if (b < 0 || b > (Q.tri ? 1 - a : 1)) continue;
          const tt = (A[0] * (B[1] * R2 - B[2] * R1) - B[0] * (A[1] * R2 - A[2] * R1) + R0 * (A[1] * B[2] - A[2] * B[1])) / det;
          if (Q.centre) { if (tt > 1e-5 && tt < tC) tC = tt; }          // passes through the central sphere
          else if (tt > 1e-5 && tt < best) { best = tt; hit = j; hu = a; hv = b; }
        }
        if (hit >= 0 && best < s - cell) break;
      }
      const seen = (() => {
        if (hit >= 0) {
          if (quads[hit].kind) return [0, 0, 0];
          const em = quads[hit].em;
          if (quads[hit].tri) return [0, 1, 2].map(k => (1 - hu - hv) * em[0][k] + hu * em[1][k] + hv * em[2][k]);
          return [0, 1, 2].map(k => (1 - hu) * (1 - hv) * em[0][k] + hu * (1 - hv) * em[1][k] + hu * hv * em[2][k] + (1 - hu) * hv * em[3][k]);
        }
        if (d[2] < 0) {
          const tt = -Pt[2] / d[2], x = Pt[0] + tt * d[0], y = Pt[1] + tt * d[1];
          return Math.hypot(x, y) < R ? emission(x, y) : [0, 0, 0];
        }
        if (C && C.copy) {
          const tt = (C.z - Pt[2]) / d[2], x = Pt[0] + tt * d[0], y = Pt[1] + tt * d[1];
          return Math.hypot(x, y) < R ? emission(x, y).map(v => v * C.k) : SKY;
        }
        if (C) {
          const tt = (C.z - Pt[2]) / d[2], gx = (Pt[0] + tt * d[0] + C.half) / (2 * C.half) * (C.n - 1), gy = (Pt[1] + tt * d[1] + C.half) / (2 * C.half) * (C.n - 1);
          if (gx >= 0 && gy >= 0 && gx <= C.n - 1 && gy <= C.n - 1) {
            const i0 = Math.min(C.n - 2, Math.floor(gx)), j0 = Math.min(C.n - 2, Math.floor(gy)), fx = gx - i0, fy = gy - j0, out = [0, 0, 0];
            for (let c = 0; c < 3; c++) {
              const g = (i, j) => C.L[3 * (j * C.n + i) + c];
              out[c] = (1 - fx) * (1 - fy) * g(i0, j0) + fx * (1 - fy) * g(i0 + 1, j0) + (1 - fx) * fy * g(i0, j0 + 1) + fx * fy * g(i0 + 1, j0 + 1);
            }
            return out;
          }
        }
        return SKY;
      })();
      // the central sphere in front of what the ray meets: it glows and lets the rest of the light through
      return tC < best && glow > 0 ? seen.map(v => v * (1 - 0.97 * glow)) : seen;
    }
    // faces i0..i1-1: four corners of three colours each (glass faces: once, in the middle, repeated)
    function run(i0, i1) {
      const out = new Float32Array(12 * (i1 - i0));
      for (let qi = i0; qi < i1; qi++) {
        const Q = quads[qi], N = Q.N;
        let tx = -N[1], ty = N[0], tz = 0;
        if (Math.abs(N[2]) > 0.999) { tx = 1; ty = 0; }
        const tl = Math.hypot(tx, ty, tz); tx /= tl; ty /= tl; tz /= tl;
        const bx = N[1] * tz - N[2] * ty, by = N[2] * tx - N[0] * tz, bz = N[0] * ty - N[1] * tx;
        const dirs = Q.kind ? dirsGlass : dirsFloor, NR = dirs.length;
        const D = dirs.map(([p, q, r]) => [p * tx + q * bx + r * N[0], p * ty + q * by + r * N[1], p * tz + q * bz + r * N[2]]);
        const at = p => {
          const Pt = [0, 1, 2].map(k => p[k] + 0.04 * (Q.cen[k] - p[k]) + 1e-3 * N[k]), acc = [0, 0, 0];
          for (const d of D) { const L = trace(Pt, d, qi); acc[0] += L[0]; acc[1] += L[1]; acc[2] += L[2]; }
          return acc.map(x => x / NR);
        };
        const o = 12 * (qi - i0);
        if (Q.centre) continue;                                          // the central sphere makes its own light
        if (Q.kind) { const c = at(Q.cen); for (let k = 0; k < 4; k++) out.set(c, o + 3 * k); }
        else Q.v.forEach((p, k) => out.set(at(p), o + 3 * k));
      }
      return out;
    }
    return { setup, setParams, run };
  }
  // Workers: started once and kept.  The geometry is sent to them when it changes, the light parameters with every
  // computation; a result that belongs to an older computation is dropped.
  const WORKER_SRC = `const core = (${lightCore.toString()})();
  onmessage = e => { const m = e.data;
    if (m.geom) core.setup(m.geom);
    else if (m.params) core.setParams(m.params);
    else postMessage({ gen: m.gen, i0: m.i0, irr: core.run(m.i0, m.i1) }); };`;
  let workersOK = typeof Worker === 'function' && typeof Blob === 'function', pool = null, lightGen = 0;
  const lightGeom = () => ({
    quads: scene.quads.map(Q => ({ v: Q.v, A: Q.A, B: Q.B, N: Q.N, cen: Q.cen, rad: Q.rad, kind: Q.kind, tri: !!Q.tri, centre: !!(Q.sphere && Q.sphere.centre) })),
    R: scene.R,
  });
  const lightParams = () => ({ C: P.ceil, grad: { r: grad.r, c: grad.c }, GI, FALL, glow: glowNow(), GLOW_L });

  // ---------------- WebGL ----------------
  const canvas = document.getElementById('gs-canvas'), statusEl = document.getElementById('gs-status');
  let broken = false;
  function problem(msg) { broken = true; console.error('glass viewer:', msg); statusEl.textContent = 'The viewer stopped: ' + msg; }
  const gl = window.__noWebGL ? null : canvas.getContext('webgl', { antialias: true, alpha: false, preserveDrawingBuffer: true });
  const c2d = gl ? null : canvas.getContext('2d');                  // without WebGL: a simpler drawing, tile by tile
  const DERIV = gl && !!gl.getExtension('OES_standard_derivatives');
  const HEAD = (DERIV ? '#extension GL_OES_standard_derivatives : enable\n#define DERIV 1\n' : '') + 'precision highp float;\n';
  const SEAM = `
    float seamOf(vec2 uv) {
    #ifdef DERIV
      vec2 px = min(uv, 1.0 - uv) / max(fwidth(uv), vec2(1e-5)); return 1.0 - smoothstep(0.0, 0.8, min(px.x, px.y));
    #else
      vec2 e = min(uv, 1.0 - uv); return 1.0 - smoothstep(0.0, 0.015, min(e.x, e.y));
    #endif
    }
    vec3 tone(vec3 x) { return clamp(x * (2.51 * x + 0.03) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0); }
    #define MILK_MAX 0.6
    float bl(vec4 c, vec2 uv) { return mix(mix(c.x, c.y, uv.x), mix(c.w, c.z, uv.x), uv.y); }`;
  const VCAM = `
    uniform vec3 Rw, Uw, Cw, eye; uniform vec2 Pj, Zr; uniform float persp;
    vec4 project(vec3 p) {
      vec3 e = p - eye; float zv = -dot(e, Cw), x = dot(e, Rw), y = dot(e, Uw);
      vec4 a = vec4(Pj.x * x, Pj.y * y, (Zr.x + Zr.y) / (Zr.y - Zr.x) * zv - 2.0 * Zr.x * Zr.y / (Zr.y - Zr.x), zv);
      vec4 b = vec4(Pj.x * x, Pj.y * y, 2.0 * (zv - Zr.x) / (Zr.y - Zr.x) - 1.0, 1.0);
      return mix(b, a, persp);
    }`;
  function program(vs, fs) {
    const sh = (t, s) => { const o = gl.createShader(t); gl.shaderSource(o, s); gl.compileShader(o); if (!gl.getShaderParameter(o, gl.COMPILE_STATUS)) problem('a shader did not compile: ' + gl.getShaderInfoLog(o)); return o; };
    const p = gl.createProgram(); gl.attachShader(p, sh(gl.VERTEX_SHADER, vs)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) { if (!broken) problem('the shaders could not be linked: ' + gl.getProgramInfoLog(p)); return null; }
    const u = {}, a = {};
    for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const nm = gl.getActiveUniform(p, i).name.replace(/\[0\]$/, ''); u[nm] = gl.getUniformLocation(p, nm); }
    for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_ATTRIBUTES); i++) { const nm = gl.getActiveAttrib(p, i).name; a[nm] = gl.getAttribLocation(p, nm); }
    return { p, u, a };
  }
  // The floor: rhombi (uv in the unit square) or, on the corner roofs, triangles (uv the weights of the second and
  // third corner; the edge between them is the fold along the short diagonal, drawn a little fainter).
  const PF = gl && program(`attribute vec3 p; attribute vec2 uv; attribute vec4 cr, cg, cb; attribute float tri;
    varying vec2 vuv; varying vec4 vr, vg, vb; varying float vt;${VCAM}
    void main() { gl_Position = project(p); vuv = uv; vr = cr; vg = cg; vb = cb; vt = tri; }`,
    HEAD + `varying vec2 vuv; varying vec4 vr, vg, vb; varying float vt; uniform float exposure;${SEAM}
    float edge(float e) {
    #ifdef DERIV
      return 1.0 - smoothstep(0.0, 0.8, e / max(fwidth(e), 1e-5));
    #else
      return 1.0 - smoothstep(0.0, 0.015, e);
    #endif
    }
    float corners(vec4 c) { return vt > 0.5 ? c.x * (1.0 - vuv.x - vuv.y) + c.y * vuv.x + c.z * vuv.y : bl(c, vuv); }
    void main() {
      float seam = vt > 0.5 ? max(edge(min(vuv.x, vuv.y)), 0.6 * edge(1.0 - vuv.x - vuv.y)) : seamOf(vuv);
      vec3 col = vec3(corners(vr), corners(vg), corners(vb)) * (1.0 - 0.35 * seam);
      gl_FragColor = vec4(pow(tone(col * exposure), vec3(1.0 / 2.2)), 1.0); }`);
  const PL = gl && program(`attribute vec3 p;${VCAM} void main() { gl_Position = project(p); }`,
    'precision mediump float; uniform vec4 col; void main() { gl_FragColor = col; }');
  const PG = gl && program(`attribute vec3 p, nrm, cen; attribute vec2 uv; attribute vec4 cr, cg, cb; attribute float tri;
    varying vec2 vuv; varying vec4 vr, vg, vb; varying vec3 vp, vn, vc; varying float vt;${VCAM}
    void main() { gl_Position = project(p); vuv = uv; vr = cr; vg = cg; vb = cb; vp = p; vn = nrm; vc = cen; vt = tri; }`,
    HEAD + `varying vec2 vuv; varying vec4 vr, vg, vb; varying vec3 vp, vn, vc; varying float vt;
    uniform vec3 eye, Cw, N[20], tint, gc[4]; uniform float O[20], sigma, exposure, back, persp, F0, gr[4], discR, ceilZ, ceilHalf, upMode, solid, ballR, centre, glowA, frost, milk, scatter; uniform vec3 glowL, cc;
    uniform sampler2D ceilTex;${SEAM}
    // triangles: uv are the barycentric weights of the second and third corner
    float seamTri(vec2 uv) {
      float e = min(min(uv.x, uv.y), 1.0 - uv.x - uv.y);
    #ifdef DERIV
      return 1.0 - smoothstep(0.0, 0.8, e / max(fwidth(e), 1e-5));
    #else
      return 1.0 - smoothstep(0.0, 0.015, e);
    #endif
    }
    float corners(vec4 c) { return vt > 0.5 ? c.x * (1.0 - vuv.x - vuv.y) + c.y * vuv.x + c.z * vuv.y : bl(c, vuv); }
    vec3 glow(vec2 xy) {
      float r = length(xy); if (r > discR) return vec3(0.0);
      vec3 c = gc[0];
      for (int i = 0; i < 3; i++) c = mix(c, gc[i + 1], smoothstep(gr[i], gr[i + 1], r));
      return c * ${GI.toFixed(3)} / (1.0 + r * r / ${(FALL * FALL).toFixed(1)}) * ${FLOOR_MEAN.toFixed(3)};
    }
    // 1 where a ray from p along d meets the central sphere (taken as the sphere around it)
    float meetsCentre(vec3 p, vec3 d) {
      vec3 o = p - cc; float b = dot(o, d), q = dot(o, o) - 2.618, h = b * b - q;
      return h > 0.0 && -b + sqrt(h) > 0.0 && q > 0.0 ? 1.0 : 0.0;
    }
    vec3 seenAlong(vec3 p, vec3 d) {
      if (d.z < -1e-4) return glow(p.xy - d.xy * p.z / d.z);
      if (upMode > 0.5 && d.z > 1e-4) { vec2 q = p.xy + d.xy * (ceilZ - p.z) / d.z;
        if (upMode > 1.5) return glow(q);
        vec2 st = q / (2.0 * ceilHalf) + 0.5;
        if (st.x > 0.0 && st.y > 0.0 && st.x < 1.0 && st.y < 1.0) return texture2D(ceilTex, st).rgb * 0.5; }
      return vec3(0.012, 0.014, 0.02);
    }
    void main() {
      vec3 d = normalize(mix(-Cw, vp - eye, persp));
      float front = dot(vn, d) < 0.0 ? 1.0 : 0.0;
      if (front + back != 1.0) discard;
      float seam = vt > 0.5 ? seamTri(vuv) : seamOf(vuv);
      if (back > 0.5) { gl_FragColor = vec4(0.0, 0.0, 0.0, 1.0 - 0.5 * seam); return; }
      float t = 1e3; vec3 r = vp - vc;
      if (ballR > 0.0) { float b = dot(r, d); t = -b + sqrt(max(b * b - dot(r, r) + ballR * ballR, 0.0)); }
      else for (int i = 0; i < 20; i++) { float dn = dot(N[i], d); if (dn > 1e-4) t = min(t, (O[i] - dot(N[i], r)) / dn); }
      vec3 T = exp(-sigma * tint * max(t, 0.0)) * (1.0 - solid);   // solid: from 90 % on, the rims close too
      float c = max(-dot(vn, d), 0.0), F = F0 + (1.0 - F0) * pow(1.0 - c, 5.0);
      vec3 rd = reflect(d, vn);
      // the reflection of the glowing tilings, blurred over a cone that widens with the frosting
      vec3 t1 = normalize(cross(rd, abs(rd.z) < 0.9 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0))), t2 = cross(rd, t1);
      float bw = 0.45 * frost;
      vec3 env = (seenAlong(vp, rd) + seenAlong(vp, normalize(rd + bw * t1)) + seenAlong(vp, normalize(rd - bw * t1))
                + seenAlong(vp, normalize(rd + bw * t2)) + seenAlong(vp, normalize(rd - bw * t2))) / 5.0;
      if (centre > 0.5) {
        // the central sphere: the same faceted glass with a light inside, opaque whatever the opacity.  It shows the lamp
        // at full power whatever the glow, which sets only how much it lights its surroundings.  The light is brightest
        // where it crosses the most glass, the glass tints it a little more where it is thick, and every triangle passes
        // it on a little differently according to how squarely it faces us; on top, the frosted reflection and the seams.
        float sh = pow(clamp(t / 3.236, 0.0, 1.0), 1.6);               // share of the full path through the middle
        vec3 inner = glowL * 1.2 * (0.3 + 0.7 * sh) * (0.55 + 0.45 * c * c) * exp(-0.06 * tint * max(t, 0.0));
        vec3 lit = (inner + 0.4 * F * env) * (1.0 - 0.35 * seam);
        gl_FragColor = vec4(pow(tone(lit * exposure), vec3(1.0 / 2.2)), 0.0);   // alpha: the share of what lies behind
        return;
      }
      // the glowing sphere: a reflection blurred by the frosting, and matte light on the faces that look at it
      float lobe = 0.0, diff = 0.0;
      if (glowA > 0.0) {
        vec3 tc = cc - vp; float dc = length(tc), sa = min(1.0, 1.618 / dc), a = asin(sa), w = 0.02 + 0.6 * frost;
        float th = acos(clamp(dot(rd, tc) / dc, -1.0, 1.0));
        lobe = a * a / (a * a + w * w) * exp(-th * th / (a * a + w * w));
        // frosted glass scatters light, so faces near the sphere brighten even when they do not face it squarely
        diff = 0.9 * frost * sa * sa * max((dot(vn, tc) / dc + 0.6) / 1.6, 0.0);
      }
      // of the light that the glass stops, a share is scattered back out (milky glass), the rest absorbed (smoky glass)
      float stopped = 1.0 - dot(T, vec3(1.0 / 3.0)), alb = scatter + MILK_MAX * milk * stopped;
      vec3 own = alb * vec3(corners(vr), corners(vg), corners(vb)) * (1.0 - F) + 0.6 * F * env * (1.0 - 0.97 * glowA * lobe)
               + (F * lobe + diff) * glowA * glowL;
      own *= 1.0 - 0.35 * seam;
      gl_FragColor = vec4(pow(tone(own * exposure), vec3(1.0 / 2.2)), dot(pow(T, vec3(1.0 / 2.2)), vec3(1.0 / 3.0)) * (1.0 - 0.35 * seam));
    }`);

  const EXPOSURE = 0.6, FLOOR_ALB = 0.6, GLASS_SCATTER = 0.07;
  let scene = null, P = null, bufs = {}, job = null, ceilTex = null, sphereNO = null;
  const round = () => P.shape === 'ball' && !scene.icosahedra;     // the painter's spheres: the path through them taken as through a ball
  // zoom null: from above, as close as needed for the tiling to fill the whole frame, corners included
  const ZOOM_TILT = 0.55;
  const view = { az: -90, el: 90, zoom: null, persp: 0 };
  let shown = [1000, 600];                                    // size of the picture on the page, for the zoom controls
  const fillZoom = (w, h) => 16 * Math.hypot(w, h) / Math.min(w, h) / Math.max(4, scene.R - 1.6);
  const zoomNow = () => view.zoom || fillZoom(shown[0], shown[1]);
  const T6 = [0, 1, 2, 0, 2, 3], UV = [[0, 0], [1, 0], [1, 1], [0, 1]];
  function buffer(name, arr) { if (!bufs[name]) bufs[name] = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, bufs[name]); gl.bufferData(gl.ARRAY_BUFFER, arr, gl.STATIC_DRAW); }
  function useAttribs(prog, list) {
    for (let i = 0; i < 8; i++) gl.disableVertexAttribArray(i);
    for (const [nm, buf, size] of list) { const l = prog.a[nm]; if (l === undefined || l < 0) continue; gl.bindBuffer(gl.ARRAY_BUFFER, bufs[buf]); gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, size, gl.FLOAT, false, 0, 0); }
  }
  function uploadGeometry() {
    // the planes through which a ray leaves a solid: its 20 faces, or one triangle of every folded face
    const planes = S => { const NRM = [], OFF = []; for (const Q of (S.quads.length > 20 ? S.quads.filter((_, i) => i % 2 === 0) : S.quads).slice(0, 20)) { NRM.push(...Q.N); OFF.push(dot3(Q.N, Q.v[0].map((x, k) => x - S.c[k]))); } return { NRM, OFF }; };
    if (scene.spheres.length) sphereNO = planes(scene.spheres[0]);
    if (scene.icosahedra || P.shape === 'roof') for (const S of scene.spheres) S.NO = planes(S);
    wireFaces();
    if (!gl) return;
    const { quads, nFloor } = scene, n = quads.length, m = n - nFloor;
    const fp = new Float32Array(18 * nFloor), fuv = new Float32Array(12 * nFloor), ft = new Float32Array(6 * nFloor);
    const gp = new Float32Array(18 * m), gn = new Float32Array(18 * m), gc = new Float32Array(18 * m), guv = new Float32Array(12 * m), gt = new Float32Array(6 * m);
    const T3 = [0, 1, 2, 0, 2, 2], UV3 = [[0, 0], [1, 0], [0, 1]];
    quads.forEach((Q, i) => {
      for (let k = 0; k < 6; k++) {
        const j = T6[k];
        if (i < nFloor) { const v = 6 * i + k, jj = Q.tri ? T3[k] : j; fp.set(Q.v[jj], 3 * v); fuv.set(Q.tri ? UV3[jj] : UV[j], 2 * v); ft[v] = Q.tri ? 1 : 0; }
        else {
          const v = 6 * (i - nFloor) + k, jj = Q.tri ? T3[k] : j;
          gp.set(Q.v[jj], 3 * v); gn.set(Q.N, 3 * v); gc.set(Q.sphere.c, 3 * v); guv.set(Q.tri ? UV3[jj] : UV[j], 2 * v); gt[v] = Q.tri ? 1 : 0;
        }
      }
    });
    buffer('fp', fp); buffer('fuv', fuv); buffer('ft', ft); buffer('gp', gp); buffer('gn', gn); buffer('gc', gc); buffer('guv', guv); buffer('gt', gt);
    const lines = [];
    const pushEdges = F => { for (let k = 0; k < F.length; k++) lines.push(...F[k], ...F[(k + 1) % F.length]); };
    scene.wire.forEach(pushEdges); scene.nWire = lines.length / 3;
    scene.upper.forEach(pushEdges); scene.nUpper = lines.length / 3 - scene.nWire;
    buffer('lines', new Float32Array(lines));
  }
  // The faces of the central solid with their outward normals, and the edges that the opaque glowing solid lets one see:
  // those of the faces turned towards the eye, each drawn once.
  function wireFaces() {
    const S = scene.spheres.find(S => S.centre), mean = F => [0, 1, 2].map(k => F.reduce((a, p) => a + p[k], 0) / F.length);
    scene.wireF = scene.wire.map(F => {
      const cen = mean(F), A = F[1].map((x, k) => x - F[0][k]), B = F[2].map((x, k) => x - F[0][k]);
      let n = cross(A, B); const c = S ? S.c : [cen[0], cen[1], cen[2] - 1];
      if (dot3(n, cen.map((x, k) => x - c[k])) < 0) n = n.map(x => -x);
      return { F, cen, n };
    });
  }
  function frontWire(cam) {
    const seen = new Set(), out = [], key = p => p.map(x => x.toFixed(4)).join(',');
    for (const { F, cen, n } of scene.wireF) {
      const d = view.persp ? cen.map((x, k) => x - cam.eye[k]) : cam.Cw.map(x => -x);
      if (dot3(n, d) >= 0) continue;
      for (let k = 0; k < F.length; k++) {
        const a = F[k], b = F[(k + 1) % F.length], ka = key(a), kb = key(b), e = ka < kb ? ka + '|' + kb : kb + '|' + ka;
        if (!seen.has(e)) { seen.add(e); out.push([a, b]); }
      }
    }
    return out;
  }
  function uploadLight() {
    if (!gl) return;
    const { quads, nFloor } = scene, n = quads.length, m = n - nFloor;
    const f = [0, 1, 2].map(() => new Float32Array(24 * nFloor)), g = [0, 1, 2].map(() => new Float32Array(24 * m));
    const lamp = [0, 0, -LAMP], cb = scene.spheres.find(S => S.centre);
    quads.forEach((Q, i) => {
      let L;
      if (i < nFloor) L = Q.v.map((p, k) => {
        const l = [p[0] - lamp[0], p[1] - lamp[1], p[2] - lamp[2]], ll = Math.hypot(...l), c = Math.max(0, dot3(Q.N, l) / ll);
        const e = emission(p[0], p[1]).map(x => x * (1 - TRANS + TRANS * c * c));
        const b = cb ? glowNow() * ballLight(p, Q.N, cb.c) : 0;
        return [0, 1, 2].map(c2 => e[c2] + FLOOR_ALB * (Q.irr[k][c2] + b * GLOW_L[c2]));
      });
      else L = Q.irr;
      const arr = i < nFloor ? f : g, base = i < nFloor ? i : i - nFloor;
      for (let k = 0; k < 6; k++) for (let c = 0; c < 3; c++) arr[c].set(L.map(x => x[c]).concat([0, 0, 0]).slice(0, 4), 4 * (6 * base + k));
    });
    buffer('fr', f[0]); buffer('fg', f[1]); buffer('fb', f[2]); buffer('gr', g[0]); buffer('gg', g[1]); buffer('gb', g[2]);
    // the reflector as a texture for the reflections in the glass
    if (!ceilTex) {                                       // a complete texture from the start, also when no reflector is used
      ceilTex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, ceilTex);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([0, 0, 0, 255]));
      for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    }
    if (P.ceil && !P.ceil.copy) {
      const C = P.ceil, px = new Uint8Array(4 * C.n * C.n);
      for (let i = 0; i < C.n * C.n; i++) for (let c = 0; c < 3; c++) px[4 * i + c] = Math.min(255, Math.round(255 * 2 * C.L[3 * i + c]));
      gl.bindTexture(gl.TEXTURE_2D, ceilTex);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, C.n, C.n, 0, gl.RGBA, gl.UNSIGNED_BYTE, px);
      for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    }
  }

  function camera(w, h) {
    const a = view.az * Math.PI / 180, b = view.el * Math.PI / 180, ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b);
    const Rw = [ca, -sa, 0], Uw = [sa * sb, ca * sb, cb], Cw = [-sa * cb, -ca * cb, sb];
    const z = view.zoom || fillZoom(w, h), Rv = 16, s = z * Math.min(w, h) / (2 * Rv);   // pixels per unit at the centre
    const D = view.persp ? 3.2 * Rv / z : 400;
    const eye = Cw.map(c => c * D), Rbig = Math.hypot(scene.R, Math.max(12, scene.zSpan + 4));
    const near = Math.max(0.2, D - Rbig), far = D + Rbig;
    const f = view.persp ? s * D : s;
    return { Rw, Uw, Cw, eye, D, near, far, Pj: [2 * f / w, 2 * f / h] };
  }
  function setCam(prog, cam) {
    const u = prog.u;
    gl.uniform3fv(u.Rw, cam.Rw); gl.uniform3fv(u.Uw, cam.Uw); gl.uniform3fv(u.Cw, cam.Cw); gl.uniform3fv(u.eye, cam.eye);
    gl.uniform2fv(u.Pj, cam.Pj); gl.uniform2f(u.Zr, cam.near, cam.far); gl.uniform1f(u.persp, view.persp);
  }
  let raf = 0;
  const request = () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; render(); }); };
  function render() {
    if (!scene || broken) return;
    try { if (gl) draw(); else draw2D(); } catch (err) { problem(String(err && err.stack || err)); }
  }

  // ---- without WebGL: the floor tile by tile from the back, then each sphere from the back, its near faces filled
  // with the share of light that the glass stops (one value per face, from the path through its middle) ----
  const toDisplay = x => Math.pow(Math.min(1, Math.max(0, x * (2.51 * x + 0.03) / (x * (2.43 * x + 0.59) + 0.14))), 1 / 2.2);
  function glowAt(x, y) { return Math.hypot(x, y) < scene.R ? emission(x, y).map(v => v * FLOOR_MEAN) : [0, 0, 0]; }
  function draw2D(size) {
    // size: the picture to be saved, {w, h} in pixels; without it the canvas on the page
    const dpr = size ? 1 : Math.min(window.devicePixelRatio || 1, 2), w = size ? size.w : canvas.parentElement.clientWidth, h = size ? size.h : (w < 640 ? 380 : Math.round(Math.min(0.6 * w, 600)));
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); if (!size) { canvas.style.height = h + 'px'; shown = [w, h]; }
    const ctx = c2d; ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = '#090b10'; ctx.fillRect(0, 0, w, h);
    const cam = camera(w, h), { quads, nFloor } = scene;
    const sp = p => {
      const e0 = p[0] - cam.eye[0], e1 = p[1] - cam.eye[1], e2 = p[2] - cam.eye[2], zv = -(e0 * cam.Cw[0] + e1 * cam.Cw[1] + e2 * cam.Cw[2]), wv = view.persp ? zv : 1;
      return [(cam.Pj[0] * (e0 * cam.Rw[0] + e1 * cam.Rw[1] + e2 * cam.Rw[2]) / wv + 1) / 2 * w, (1 - cam.Pj[1] * (e0 * cam.Uw[0] + e1 * cam.Uw[1] + e2 * cam.Uw[2]) / wv) / 2 * h, zv];
    };
    const path = pts => { ctx.beginPath(); ctx.moveTo(pts[0][0], pts[0][1]); for (let k = 1; k < pts.length; k++) ctx.lineTo(pts[k][0], pts[k][1]); ctx.closePath(); };
    const rgb = c => `rgb(${Math.round(255 * c[0])},${Math.round(255 * c[1])},${Math.round(255 * c[2])})`;
    // the floor
    const lampZ = -LAMP, fl = [], centreBall0 = scene.spheres.find(S => S.centre);
    for (let i = 0; i < nFloor; i++) {
      const Q = quads[i], pts = Q.v.map(sp), L = [0, 0, 0];
      Q.v.forEach((p, k) => {
        const l = [p[0], p[1], p[2] - lampZ], ll = Math.hypot(...l), c = Math.max(0, dot3(Q.N, l) / ll), e = emission(p[0], p[1]);
        const b = centreBall0 ? glowNow() * ballLight(p, Q.N, centreBall0.c) : 0;
        for (let ch = 0; ch < 3; ch++) L[ch] += (e[ch] * (1 - TRANS + TRANS * c * c) + FLOOR_ALB * (Q.irr[k][ch] + b * GLOW_L[ch])) / Q.v.length;
      });
      fl.push([pts, pts.reduce((s, p) => s + p[2], 0) / pts.length, L.map(x => toDisplay(x * EXPOSURE))]);
    }
    fl.sort((a, b) => b[1] - a[1]);
    ctx.lineJoin = 'round'; ctx.lineWidth = 0.6;
    for (const [pts, , col] of fl) { path(pts); ctx.fillStyle = rgb(col); ctx.fill(); ctx.strokeStyle = rgb(col.map(x => x * 0.82)); ctx.stroke(); }
    // lines: the transparent sphere in the centre, and optionally the upper tiling
    const wire = () => {
      ctx.lineWidth = 1; ctx.strokeStyle = `rgba(82, 82, 87, ${0.9 - 0.55 * glowNow()})`;
      if (glowNow() > 0 && scene.wireF) for (const E of frontWire(cam)) { path(E.map(sp)); ctx.stroke(); }
      else for (const F of scene.wire) { path(F.map(sp)); ctx.stroke(); }
    };
    const centreBall = scene.spheres.find(S => S.centre);
    if (!centreBall) wire();
    if (document.getElementById('gs-outline').checked) { ctx.strokeStyle = 'rgba(242, 242, 255, 0.22)'; for (const F of scene.upper) { path(F.map(sp)); ctx.stroke(); } }
    // the glass
    if (!scene.spheres.length) return;
    const o = Math.min(+document.getElementById('gs-opacity').value / 100, 0.999), wS = Math.min(1, Math.max(0, (o - 0.9) / 0.0999));
    const sigma = -Math.log(1 - o), solid = wS * wS * (3 - 2 * wS), tint = [1, 1.08, 1.2], R = (1 + Math.sqrt(5)) / 2;
    const order = scene.spheres.map(S => [S, -dot3(S.c.map((x, k) => x - cam.eye[k]), cam.Cw)]).sort((a, b) => b[1] - a[1]);
    const g = glowNow();
    for (const [S] of order) {
      if (S.centre) {                                                  // the central sphere, glowing
        if (g <= 0) { wire(); continue; }
        const R = (1 + Math.sqrt(5)) / 2, tint = [1, 1.08, 1.2];
        for (const Q of S.quads) {
          let d = view.persp ? Q.cen.map((x, k) => x - cam.eye[k]) : cam.Cw.map(x => -x); const dl = Math.hypot(...d); d = d.map(x => x / dl);
          if (dot3(Q.N, d) >= 0) continue;
          const r = Q.cen.map((x, k) => x - S.c[k]), b = dot3(r, d), t = -b + Math.sqrt(Math.max(b * b - dot3(r, r) + R * R, 0));
          const c = Math.max(-dot3(Q.N, d), 0), sh = Math.pow(Math.min(1, t / 3.236), 1.6);
          const col = GLOW_L.map((x, k) => toDisplay(x * 1.2 * (0.3 + 0.7 * sh) * (0.55 + 0.45 * c * c) * Math.exp(-0.06 * tint[k] * t) * EXPOSURE));
          ctx.globalAlpha = 1; path(Q.v.map(sp)); ctx.fillStyle = rgb(col.map(x => Math.min(1, x))); ctx.fill();
        }
        wire();
        continue;
      }
      const faces = S.quads.map(Q => {
        let d = view.persp ? Q.cen.map((x, k) => x - cam.eye[k]) : cam.Cw.map(x => -x); const dl = Math.hypot(...d); d = d.map(x => x / dl);
        return { Q, d, front: dot3(Q.N, d) < 0, pts: Q.v.map(sp) };
      });
      ctx.lineWidth = 0.7; ctx.strokeStyle = 'rgba(0, 0, 0, 0.35)';
      for (const f of faces) if (!f.front) { path(f.pts); ctx.stroke(); }     // the far side, seen through the glass
      for (const f of faces) {
        if (!f.front) continue;
        const { Q, d } = f, r = Q.cen.map((x, k) => x - S.c[k]);
        let t = 1e3;
        const NO = S.NO || sphereNO;
        if (round()) { const b = dot3(r, d); t = -b + Math.sqrt(Math.max(b * b - dot3(r, r) + R * R, 0)); }
        else for (let i = 0; i < 20; i++) { const N = NO.NRM.slice(3 * i, 3 * i + 3), dn = dot3(N, d); if (dn > 1e-4) t = Math.min(t, (NO.OFF[i] - dot3(N, r)) / dn); }
        const T = tint.map(k => Math.exp(-sigma * k * Math.max(t, 0)) * (1 - solid));
        const c = Math.max(-dot3(Q.N, d), 0), F = 0.04 + 0.96 * Math.pow(1 - c, 5);
        const rf = d.map((x, k) => x - 2 * dot3(d, Q.N) * Q.N[k]);
        let seen = [0.012, 0.014, 0.02];
        if (rf[2] < -1e-4) seen = glowAt(Q.cen[0] - rf[0] * Q.cen[2] / rf[2], Q.cen[1] - rf[1] * Q.cen[2] / rf[2]);
        else if (rf[2] > 1e-4 && P.ceil && P.ceil.copy) { const s2 = (P.ceil.z - Q.cen[2]) / rf[2]; seen = glowAt(Q.cen[0] + s2 * rf[0], Q.cen[1] + s2 * rf[1]); }
        const irr = [0, 1, 2].map(ch => Q.irr.reduce((a, x) => a + x[ch], 0) / Q.irr.length);
        const fr = frostNow(), lobe = g > 0 && centreBall ? ballLobe(Q.cen, rf, centreBall.c, 0.02 + 0.6 * fr) : 0;
        const diff = g > 0 && centreBall ? 0.9 * fr * ballLight(Q.cen, Q.N, centreBall.c, 0.6) : 0;
        const alb = GLASS_SCATTER + MILK_MAX * milkNow() * (1 - T.reduce((a, x) => a + x, 0) / 3);
        const own = irr.map((x, ch) => toDisplay((alb * x * (1 - F) + 0.6 * F * seen[ch] * (1 - 0.97 * g * lobe) + (F * lobe + diff) * g * GLOW_L[ch]) * EXPOSURE));
        const Td = T.reduce((a, x) => a + Math.pow(x, 1 / 2.2), 0) / 3, a = Math.max(1 - Td, 1e-3);
        ctx.globalAlpha = a; path(f.pts); ctx.fillStyle = rgb(own.map(x => Math.min(1, x / a))); ctx.fill();
        ctx.globalAlpha = 1; ctx.strokeStyle = 'rgba(0, 0, 0, 0.3)'; ctx.stroke();
      }
    }
  }
  function draw(size) {
    // size: the picture to be saved, {w, h} in pixels; without it the canvas on the page
    const dpr = size ? 1 : Math.min(window.devicePixelRatio || 1, 2), w = size ? size.w : canvas.parentElement.clientWidth, h = size ? size.h : (w < 640 ? 380 : Math.round(Math.min(0.6 * w, 600)));
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); if (!size) { canvas.style.height = h + 'px'; shown = [w, h]; }
    const cam = camera(w, h);
    gl.viewport(0, 0, canvas.width, canvas.height);
    gl.clearColor(0.035, 0.043, 0.063, 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.depthMask(true); gl.disable(gl.BLEND);
    // the floor
    gl.useProgram(PF.p); setCam(PF, cam); gl.uniform1f(PF.u.exposure, EXPOSURE);
    useAttribs(PF, [['p', 'fp', 3], ['uv', 'fuv', 2], ['cr', 'fr', 4], ['cg', 'fg', 4], ['cb', 'fb', 4], ['tri', 'ft', 1]]);
    gl.drawArrays(gl.TRIANGLES, 0, 6 * scene.nFloor);
    // lines: the transparent icosahedron in the centre, and optionally every tile of the upper plane
    gl.useProgram(PL.p); setCam(PL, cam); useAttribs(PL, [['p', 'lines', 3]]);
    gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false);
    const centreBall = scene.spheres.find(S => S.centre);
    const wireAlpha = () => 0.9 - 0.55 * glowNow();                  // dark lines on the clear sphere, pencil grey on the white
    if (!centreBall) { gl.uniform4f(PL.u.col, 0.32, 0.32, 0.34, wireAlpha()); gl.drawArrays(gl.LINES, 0, scene.nWire); }
    if (document.getElementById('gs-outline').checked) { gl.uniform4f(PL.u.col, 0.95, 0.95, 1.0, 0.22); gl.drawArrays(gl.LINES, scene.nWire, scene.nUpper); }
    // the glass, sphere by sphere from the back to the front: first the far side, then the near side
    if (scene.spheres.length) {
      gl.useProgram(PG.p); setCam(PG, cam);
      const u = PG.u;
      gl.uniform3fv(u.N, sphereNO.NRM); gl.uniform1fv(u.O, sphereNO.OFF); gl.uniform1f(u.ballR, round() ? (1 + Math.sqrt(5)) / 2 : 0);
      const o = Math.min(+document.getElementById('gs-opacity').value / 100, 0.999), w = Math.min(1, Math.max(0, (o - 0.9) / 0.0999));
      gl.uniform1f(u.sigma, -Math.log(1 - o)); gl.uniform3f(u.tint, 1, 1.08, 1.2); gl.uniform1f(u.solid, w * w * (3 - 2 * w));
      gl.uniform1f(u.exposure, EXPOSURE); gl.uniform1f(u.F0, 0.04);
      gl.uniform3fv(u.gc, grad.c.flat()); gl.uniform1fv(u.gr, grad.r); gl.uniform1f(u.discR, scene.R);
      gl.uniform1f(u.ceilZ, P.ceil ? P.ceil.z : 0); gl.uniform1f(u.ceilHalf, P.ceil ? P.ceil.half : 1);
      gl.uniform1f(u.upMode, !P.ceil ? 0 : P.ceil.copy ? 2 : 1);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, ceilTex); gl.uniform1i(u.ceilTex, 0);
      useAttribs(PG, [['p', 'gp', 3], ['nrm', 'gn', 3], ['cen', 'gc', 3], ['uv', 'guv', 2], ['cr', 'gr', 4], ['cg', 'gg', 4], ['cb', 'gb', 4], ['tri', 'gt', 1]]);
      gl.blendFuncSeparate(gl.ONE, gl.SRC_ALPHA, gl.ZERO, gl.ONE);
      const order = scene.spheres.map((S, i) => [i, -dot3(S.c.map((x, k) => x - cam.eye[k]), cam.Cw)]).sort((a, b) => b[1] - a[1]);
      const per = 6 * scene.spheres[0].quads.length, g = glowNow();
      gl.uniform1f(u.glowA, g); gl.uniform1f(u.frost, frostNow()); gl.uniform3fv(u.glowL, GLOW_L);
      gl.uniform1f(u.milk, milkNow()); gl.uniform1f(u.scatter, GLASS_SCATTER); gl.uniform3fv(u.cc, centreBall ? centreBall.c : [0, 0, -1e3]);
      const glassAttribs = [['p', 'gp', 3], ['nrm', 'gn', 3], ['cen', 'gc', 3], ['uv', 'guv', 2], ['cr', 'gr', 4], ['cg', 'gg', 4], ['cb', 'gb', 4], ['tri', 'gt', 1]];
      for (const [i] of order) {
        const S = scene.spheres[i];
        gl.uniform1f(u.centre, S.centre ? 1 : 0);
        if (S.centre) {
          if (g > 0) { gl.uniform1f(u.back, 0); gl.drawArrays(gl.TRIANGLES, per * i, per); }
          // its outline on top of it, then back to the glass
          gl.useProgram(PL.p); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.uniform4f(PL.u.col, 0.32, 0.32, 0.34, wireAlpha());
          if (g > 0) {                                                   // opaque: only the edges in front
            const E = frontWire(cam); buffer('front', new Float32Array(E.flat(2)));
            useAttribs(PL, [['p', 'front', 3]]); gl.drawArrays(gl.LINES, 0, 2 * E.length);
          } else { useAttribs(PL, [['p', 'lines', 3]]); gl.drawArrays(gl.LINES, 0, scene.nWire); }
          gl.useProgram(PG.p); useAttribs(PG, glassAttribs); gl.blendFuncSeparate(gl.ONE, gl.SRC_ALPHA, gl.ZERO, gl.ONE);
          continue;
        }
        if (S.NO) { gl.uniform3fv(u.N, S.NO.NRM); gl.uniform1fv(u.O, S.NO.OFF); }
        for (const b of [1, 0]) { gl.uniform1f(u.back, b); gl.drawArrays(gl.TRIANGLES, per * i, per); }
      }
    }
    gl.depthMask(true); gl.disable(gl.BLEND);
  }

  // ---------------- building and lighting, in slices so that the page stays responsive ----------------
  const RINGS = [0, 4.5, 8.5, 11.5, 14, 16, 19.5, 39];   // radii out to which decagons carry a sphere; the last: all of the disc
  function settings() {
    return { steps: +document.getElementById('gs-height').value, rmax: RINGS[+document.getElementById('gs-rings').value], ceilZ: +document.getElementById('gs-up-height').value };
  }
  function rebuild() {
    const S = settings();
    P = { steps: S.steps, rmax: S.rmax, shape, roof };
    scene = buildScene(P);
    P.ceil = upperLight(scene, upMode, S.ceilZ + scene.ceilLift);
    uploadGeometry(); uploadLight(); request();
    relight();
  }
  function lightDone() {
    uploadLight(); request(); job = null;
    if (wantSave) { wantSave = false; setTimeout(savePicture, 50); }
    statusEl.textContent = `${scene.spheres.filter(S => !S.centre).length} glass ${scene.icosahedra ? 'icosahedra' : 'spheres'}.` + (gl ? '' : ' Drawn in a simpler way, because WebGL is switched off in this browser.');
  }
  function relight() {
    const gen = ++lightGen, quads = scene.quads, total = quads.length, CHUNK = 200;
    if (job && job.stop) job.stop();
    job = { gen };
    let done = 0, last = 0;
    statusEl.textContent = 'Computing light… 0 %';
    const store = (i0, irr) => {
      for (let i = 0; i < irr.length / 12; i++) { const o = 12 * i; quads[i0 + i].irr = [0, 1, 2, 3].map(k => [irr[o + 3 * k], irr[o + 3 * k + 1], irr[o + 3 * k + 2]]); }
      done += irr.length / 12;
      statusEl.textContent = `Computing the light: ${Math.round(100 * done / total)} %`;
      if (done >= total) { if (gen === lightGen && job && job.gen === gen) lightDone(); return; }
      if (performance.now() - last > 400) { uploadLight(); request(); last = performance.now(); }
    };
    const queue = [];
    for (let a = 0; a < total; a += CHUNK) queue.push([a, Math.min(total, a + CHUNK)]);
    // here, in slices, if workers cannot be used
    const onMainThread = () => {
      if (gen !== lightGen) return;
      done = 0;
      const core = lightCore(); core.setup(lightGeom()); core.setParams(lightParams());
      const todo = queue.slice();
      job.stop = () => { todo.length = 0; };
      (function slice() {
        if (gen !== lightGen || broken) return;
        const t0 = performance.now();
        try { while (todo.length && performance.now() - t0 < 24) { const [a, b] = todo.shift(); store(a, core.run(a, b)); } }
        catch (err) { problem(String(err && err.stack || err)); return; }
        if (todo.length) setTimeout(slice, 0);
      })();
    };
    if (!workersOK) { onMainThread(); return; }
    try {
      if (!pool) {
        const url = URL.createObjectURL(new Blob([WORKER_SRC], { type: 'text/javascript' }));
        const n = Math.max(1, Math.min(8, (navigator.hardwareConcurrency || 4) - 1));
        pool = { workers: [], scene: null, queue: [] };
        for (let k = 0; k < n; k++) {
          const w = new Worker(url); w.busy = false;
          w.onmessage = e => {
            w.busy = false;
            if (e.data.gen === lightGen && pool && pool.store) pool.store(e.data.i0, e.data.irr);   // the current computation's bookkeeping
            feed(w);
          };
          w.onerror = e => {
            if (e.preventDefault) e.preventDefault();
            if (!pool) return;
            for (const x of pool.workers) x.terminate();
            pool = null; workersOK = false; onMainThread();
          };
          pool.workers.push(w);
        }
      }
      if (pool.scene !== scene) { const geom = lightGeom(); for (const w of pool.workers) w.postMessage({ geom }); pool.scene = scene; }
      const params = lightParams();
      for (const w of pool.workers) w.postMessage({ params });
      pool.queue = queue; pool.gen = gen; pool.store = store;
      for (const w of pool.workers) if (!w.busy) feed(w);
    } catch (err) { if (pool) for (const x of pool.workers) x.terminate(); pool = null; workersOK = false; onMainThread(); }
  }
  function feed(w) {
    if (!pool || !pool.queue.length) return;
    const [a, b] = pool.queue.shift();
    w.busy = true; w.postMessage({ gen: pool.gen, i0: a, i1: b });
  }

  // ---------------- controls ----------------
  function pressGroup(attr, val) { root.querySelectorAll(`[data-${attr}]`).forEach(b => b.setAttribute('aria-pressed', b.dataset[attr] === String(val) ? 'true' : 'false')); }
  root.querySelectorAll('[data-view]').forEach(b => b.addEventListener('click', () => {
    if (b.dataset.view === 'top') Object.assign(view, { az: -90, el: 90, zoom: null }); else Object.assign(view, { az: -90, el: 34, zoom: ZOOM_TILT });
    pressGroup('view', b.dataset.view); request();
  }));
  root.querySelectorAll('[data-proj]').forEach(b => b.addEventListener('click', () => { view.persp = +b.dataset.proj; pressGroup('proj', b.dataset.proj); request(); }));
  root.querySelectorAll('[data-grad]').forEach(b => b.addEventListener('click', () => {
    grad = GRADS[b.dataset.grad]; pressGroup('grad', b.dataset.grad);
    P.ceil = upperLight(scene, upMode, +document.getElementById('gs-up-height').value + scene.ceilLift); uploadLight(); request(); relight();
  }));
  const readouts = () => {
    document.getElementById('gs-opacity-v').textContent = document.getElementById('gs-opacity').value + ' %';
    document.getElementById('gs-glow-v').textContent = document.getElementById('gs-glow').value + ' %';
    document.getElementById('gs-frost-v').textContent = document.getElementById('gs-frost').value + ' %';
    document.getElementById('gs-milk-v').textContent = document.getElementById('gs-milk').value + ' %';
    document.getElementById('gs-height-v').textContent = document.getElementById('gs-height').value;
    const nr = +document.getElementById('gs-rings').value;
    document.getElementById('gs-rings-v').textContent = nr === 7 ? 'all' : nr;
    const c = +document.getElementById('gs-up-height').value;
    document.getElementById('gs-up-height-v').textContent = c;
  };
  document.getElementById('gs-opacity').addEventListener('input', () => { readouts(); request(); });
  let glowTimer = 0;                                         // the glow also lights the neighbourhood: computed once the slider rests
  document.getElementById('gs-glow').addEventListener('input', () => { readouts(); if (scene) uploadLight(); request(); clearTimeout(glowTimer); glowTimer = setTimeout(() => { if (scene) relight(); }, 250); });
  document.getElementById('gs-frost').addEventListener('input', () => { readouts(); request(); });
  document.getElementById('gs-milk').addEventListener('input', () => { readouts(); request(); });
  for (const id of ['gs-height', 'gs-rings', 'gs-up-height']) {
    let timer = 0;
    document.getElementById(id).addEventListener('input', () => { readouts(); clearTimeout(timer); timer = setTimeout(rebuild, 120); });
  }
  document.getElementById('gs-outline').addEventListener('change', request);
  // The current view as a 3840 x 2160 picture (4K, as for a television in art mode), saved without loss as PNG.
  const saveBtn = document.getElementById('gs-save');
  let wantSave = false;
  function savePicture() {
    if (job) { wantSave = true; saveBtn.disabled = true; statusEl.textContent = 'The picture will be saved when the light is computed.'; return; }
    let W = 3840, H = 2160;
    if (gl) {
      const m = Math.min(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE), ...gl.getParameter(gl.MAX_VIEWPORT_DIMS));
      if (W > m) { H = Math.round(H * m / W); W = m; }
    }
    try {
      if (gl) draw({ w: W, h: H }); else draw2D({ w: W, h: H });
      canvas.toBlob(blob => {
        if (blob) {
          const a = document.createElement('a');
          a.href = URL.createObjectURL(blob); a.download = `penrose-glass-spheres-${W}x${H}.png`;
          document.body.appendChild(a); a.click(); a.remove();
          setTimeout(() => URL.revokeObjectURL(a.href), 10000);
        } else problem('the browser could not save the picture');
        saveBtn.disabled = false; request();
      }, 'image/png');
    } catch (err) { problem(String(err && err.stack || err)); }
  }
  saveBtn.addEventListener('click', savePicture);
  root.querySelectorAll('[data-shape]').forEach(b => b.addEventListener('click', () => { shape = b.dataset.shape; pressGroup('shape', shape); rebuild(); }));
  const shapesFree = () => root.querySelectorAll('[data-shape]').forEach(b => { b.disabled = roof === 'pentasia'; });
  root.querySelectorAll('[data-roof]').forEach(b => b.addEventListener('click', () => { roof = b.dataset.roof; pressGroup('roof', roof); shapesFree(); rebuild(); }));
  root.querySelectorAll('[data-up]').forEach(b => b.addEventListener('click', () => {
    upMode = b.dataset.up; pressGroup('up', upMode);
    document.getElementById('gs-up-height').disabled = upMode === 'off';
    P.ceil = upperLight(scene, upMode, +document.getElementById('gs-up-height').value + scene.ceilLift); uploadLight(); request(); relight();
  }));

  const pointers = new Map();
  let drag = null, pinch = null;
  const local = ev => { const r = canvas.getBoundingClientRect(); return [ev.clientX - r.left, ev.clientY - r.top]; };
  canvas.addEventListener('pointerdown', ev => {
    canvas.setPointerCapture(ev.pointerId); pointers.set(ev.pointerId, local(ev));
    if (pointers.size === 2) { const [a, b] = [...pointers.values()]; drag = null; pinch = Math.hypot(a[0] - b[0], a[1] - b[1]); return; }
    drag = [ev.clientX, ev.clientY, view.az, view.el];
  });
  canvas.addEventListener('pointermove', ev => {
    if (pointers.has(ev.pointerId)) pointers.set(ev.pointerId, local(ev));
    if (pinch && pointers.size === 2) {
      const [a, b] = [...pointers.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
      if (d > 0) { view.zoom = Math.max(0.3, Math.min(8, zoomNow() * d / pinch)); pinch = d; request(); }
      return;
    }
    if (!drag) return;
    view.az = drag[2] - (ev.clientX - drag[0]) * 0.4;
    view.el = Math.max(6, Math.min(90, drag[3] + (ev.clientY - drag[1]) * 0.3));
    pressGroup('view', view.el > 89 ? 'top' : 'none'); request();
  });
  const up = ev => { pointers.delete(ev.pointerId); if (pointers.size < 2) pinch = null; if (!pointers.size) drag = null; };
  canvas.addEventListener('pointerup', up); canvas.addEventListener('pointercancel', up);
  canvas.addEventListener('wheel', ev => {
    if (!(ev.ctrlKey || document.activeElement === canvas)) return;
    ev.preventDefault();
    view.zoom = Math.max(0.3, Math.min(8, zoomNow() * Math.exp(-ev.deltaY * (ev.ctrlKey ? 0.01 : 0.0015)))); request();
  }, { passive: false });
  canvas.addEventListener('dblclick', () => { view.zoom = view.el > 89 ? null : ZOOM_TILT; request(); });
  canvas.addEventListener('keydown', ev => {
    const m = { ArrowLeft: [-5, 0], ArrowRight: [5, 0], ArrowUp: [0, 4], ArrowDown: [0, -4] }[ev.key];
    if (m) { ev.preventDefault(); view.az += m[0]; view.el = Math.max(6, Math.min(90, view.el + m[1])); request(); }
    const z = { '+': 1.25, '=': 1.25, '-': 0.8 }[ev.key];
    if (z) { ev.preventDefault(); view.zoom = Math.max(0.3, Math.min(8, zoomNow() * z)); request(); }
  });
  window.addEventListener('resize', request);
  if (!gl || (PF && PL && PG)) { try { readouts(); rebuild(); } catch (err) { problem(String(err && err.stack || err)); } }
}
