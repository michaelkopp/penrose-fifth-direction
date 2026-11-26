// Painting with c: an image (or a sample, or a few words) sets c(x); the tiling is computed in the browser.
import { dual, stars, positions, draw, fitCanvas, GridField, greyToC, INK, PLAIN, GAMMA } from './tiling.js';

const OUTLINE = { ink: '#9097aa', plain: '#8f99b8' };

// ----- samples, as functions of (x, y) in [-1, 1] x [-a, a] returning grey (0 white, 1 black) -----
function sphere(x, y) {
  const X = 150 * x, Y = 150 * y;
  if (X > -144 && X < -116 && Math.abs(Y) < 100) return Math.min(9, Math.max(0, Math.floor((100 - Y) / 20))) / 9 * 0.999;
  const cx = 35, R = 88, r2 = (X - cx) ** 2 + Y ** 2;
  if (r2 >= R * R) return 0;
  const nz = Math.sqrt(R * R - r2) / R, nx = (X - cx) / R, ny = Y / R;
  const L = [-0.55, 0.45, 0.70], ln = Math.hypot(...L);
  const lam = Math.max(0, (nx * L[0] + ny * L[1] + nz * L[2]) / ln);
  return 1 - 0.92 * lam ** 0.8;
}
function rosette(x, y) {
  const X = 130 * x, Y = 130 * y, r = Math.hypot(X, Y), th = Math.atan2(Y, X);
  let g = 0;
  const rho = 100 * (0.40 + 0.60 * Math.cos(2.5 * (th - Math.PI / 2)) ** 2);
  if (r < rho) g = 0.15 + 0.85 * (r / rho) ** 2;
  const rho2 = 62 * (0.40 + 0.60 * Math.cos(2.5 * (th - Math.PI / 2) + Math.PI / 2) ** 2);
  if (r < rho2) g = 0.95 - 0.8 * (r / rho2);
  if (r < 14) g = 1;
  if (r > 112 && r < 122) g = 0.5 + 0.45 * Math.cos(10 * th) ** 2;
  return g;
}
function moon(x, y) {
  // a crescent with a soft night sky behind it, and a few stars
  const r1 = Math.hypot(x - 0.1, y), r2 = Math.hypot(x - 0.33, y - 0.12);
  let g = 0.55 + 0.25 * y;                                  // sky, darker towards the top
  if (r1 < 0.52 && r2 > 0.46) g = 0.04 + 0.12 * Math.max(0, (r1 - 0.3) / 0.22);
  else if (r1 < 0.52) g = 0.82;
  const S = [[-0.7, 0.45], [-0.45, -0.4], [0.75, -0.35], [0.82, 0.48], [-0.85, -0.05], [0.55, 0.62]];
  for (const [sx, sy] of S) if (Math.hypot(x - sx, y - sy) < 0.035) g = 0;
  return Math.min(1, Math.max(0, g));
}
const SAMPLES = { sphere: [sphere, 210 / 300], rosette: [rosette, 1], moon: [moon, 0.7] };

export function initPainter() {
  const canvas = document.getElementById('pt-canvas'), drop = document.getElementById('pt-drop');
  const status = document.getElementById('pt-status');
  const fileIn = document.getElementById('pt-file'), textIn = document.getElementById('pt-text');
  const widthIn = document.getElementById('pt-width'), widthV = document.getElementById('pt-width-v');
  const invert = document.getElementById('pt-invert');
  const sampleBtns = [...document.querySelectorAll('#pt-sample button')], styleBtns = [...document.querySelectorAll('#pt-style button')];
  let source = { kind: 'sample', name: 'sphere' }, style = 'ink', result = null, busy = 0;
  // drawing: a white sketch on which the strokes are drawn in black, grey or white
  const SK_W = 1200, SK_H = 800;
  const panel = document.getElementById('painter'), drawBtn = document.getElementById('pt-draw');
  const drawBar = document.getElementById('pt-drawbar');
  const penBtns = [...document.querySelectorAll('#pt-pen button')], brushBtns = [...document.querySelectorAll('#pt-brush button')];
  const PEN = { black: ['#000', 'rgba(18, 26, 48, 0.6)'], grey: ['#808080', 'rgba(18, 26, 48, 0.3)'], eraser: ['#fff', 'rgba(246, 241, 231, 0.85)'] };
  let sketch = null, pen = 'black', brush = 8, stroke = null;
  function clearSketch() {
    const g = sketch.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, SK_W, SK_H);
  }
  function setDrawing(on) {
    panel.classList.toggle('drawing', on); drawBar.hidden = !on; drawBtn.setAttribute('aria-pressed', on ? 'true' : 'false');
  }

  // grey values on a grid of nx x ny samples, rows upwards; returns {grey, nx, ny}
  function greyGrid(nx, ny) {
    const grey = new Float32Array(nx * ny);
    if (source.kind === 'sample') {
      const [f, a] = SAMPLES[source.name];
      for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
        grey[iy * nx + ix] = f(-1 + 2 * ix / (nx - 1), (-1 + 2 * iy / (ny - 1)) * a);
      }
      return grey;
    }
    const off = document.createElement('canvas'); off.width = nx; off.height = ny;
    const g = off.getContext('2d');
    g.fillStyle = '#fff'; g.fillRect(0, 0, nx, ny);
    if (source.kind === 'sketch') g.drawImage(sketch, 0, 0, nx, ny);
    else if (source.kind === 'image') {
      // keep the proportions; crop the middle of very tall images
      const iw = source.img.naturalWidth, ih = source.img.naturalHeight, a = (ny - 1) / (nx - 1);
      const sh = Math.min(ih, iw * a), sy = (ih - sh) / 2;
      g.drawImage(source.img, 0, sy, iw, sh, 0, 0, nx, ny);
    }
    else {
      g.fillStyle = '#000'; g.textAlign = 'center'; g.textBaseline = 'middle';
      g.font = `700 ${source.fs}px Adventor, "Century Gothic", sans-serif`;
      source.lines.forEach((s, i) => g.fillText(s, nx / 2, ny / 2 + (i - (source.lines.length - 1) / 2) * source.fs * 1.02));
    }
    const d = g.getImageData(0, 0, nx, ny).data;
    for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
      const o = 4 * ((ny - 1 - iy) * nx + ix);
      grey[iy * nx + ix] = 1 - (0.299 * d[o] + 0.587 * d[o + 1] + 0.114 * d[o + 2]) / 255;
    }
    return grey;
  }

  function aspect() {
    if (source.kind === 'sample') return SAMPLES[source.name][1];
    if (source.kind === 'image') return Math.min(1.5, source.img.naturalHeight / source.img.naturalWidth);
    if (source.kind === 'sketch') return SK_H / SK_W;
    return source.aspect;
  }

  function compute() {
    const width = +widthIn.value, a = aspect();
    const height = Math.round(width * a);
    const h = Math.max(0.5, width / 420);
    const nx = Math.round(width / h) + 1, ny = Math.round(height / h) + 1;
    if (source.kind === 'text') {
      // fit the words into the grid
      const g = document.createElement('canvas').getContext('2d');
      g.font = '700 100px Adventor, "Century Gothic", sans-serif';
      const wmax = Math.max(...source.lines.map(s => g.measureText(s).width));
      source.fs = Math.min(100 * nx * 0.9 / wmax, ny * 0.8 / source.lines.length);
    }
    let grey = greyGrid(nx, ny);
    const vals = new Float32Array(nx * ny);
    for (let i = 0; i < vals.length; i++) {
      const gg = invert.checked ? 1 - grey[i] : grey[i];
      vals[i] = style === 'ink' ? greyToC(gg) : 0.5 * Math.min(1, Math.max(0, gg));
    }
    const X0 = -width / 2, Y0 = -height / 2;
    const F = new GridField(vals, nx, ny, X0, Y0, h, Math.max(1, h));
    const m = 3;
    const T = dual({ box: { x0: X0 - m, x1: X0 + width + m, y0: Y0 - m, y1: Y0 + height + m }, gamma: GAMMA, field: F });
    const S = stars(T), P = positions(T);
    return { T, S, P, width, height, style };
  }

  function show() {
    const R = result;
    const W = Math.min(drop.clientWidth, 1100), scale = (W - 2) / R.width, H = Math.round(R.height * scale);
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    paintTo(ctx, R, scale, w, h, Math.min(0.5, 0.08 * scale));
  }

  function paintTo(ctx, R, scale, w, h, lw) {
    const pal = R.style === 'ink' ? INK : PLAIN;
    ctx.fillStyle = pal['00']; ctx.fillRect(0, 0, w, h);
    ctx.save(); ctx.beginPath(); ctx.rect(0, 0, w, h); ctx.clip();
    draw(ctx, R.T, R.P, { scale, ox: w / 2, oy: h / 2 }, i => pal[`${R.S.ink[i]}${R.T.thin[i]}`], { colour: OUTLINE[R.style], width: lw });
    ctx.restore();
  }

  async function run() {
    const my = ++busy;
    status.textContent = 'Painting…';
    widthV.textContent = widthIn.value;
    await new Promise(r => setTimeout(r, 30));
    try { await document.fonts.load('700 100px Adventor'); } catch (e) { /* fallback font */ }
    if (my !== busy) return;
    const t0 = performance.now();
    result = compute();
    if (my !== busy) return;
    show();
    const R = result;
    let n = 0, dark = 0;
    for (let i = 0; i < R.T.n; i++) {
      if (Math.abs(R.T.gx[i]) < R.width / 2 && Math.abs(R.T.gy[i]) < R.height / 2) { n++; dark += R.S.ink[i]; }
    }
    status.innerHTML = `<strong>${n.toLocaleString('en-US').replace(/,/g, ' ')} tiles</strong>, ${R.width} × ${R.height} tile edges, ` +
      (R.style === 'ink' ? `${Math.round(100 * dark / n)} % of them dark, ` : '') + (performance.now() - t0 < 100 ? 'painted in under 0.1 s.' : `painted in ${((performance.now() - t0) / 1000).toFixed(1)} s.`);
  }

  function setSample(name) {
    source = { kind: 'sample', name }; setDrawing(false);
    sampleBtns.forEach(b => b.setAttribute('aria-pressed', b.dataset.v === name ? 'true' : 'false'));
    run();
  }
  function setImage(file) {
    if (!file || !file.type.startsWith('image/')) { status.textContent = 'That file is not an image. Choose a PNG, JPEG or similar.'; return; }
    const img = new Image();
    img.onload = () => { source = { kind: 'image', img }; setDrawing(false); sampleBtns.forEach(b => b.setAttribute('aria-pressed', 'false')); run(); };
    img.onerror = () => { status.textContent = 'The image could not be read. Try a PNG or JPEG file.'; };
    img.src = URL.createObjectURL(file);
  }
  function setText(s) {
    s = s.trim(); if (!s) return;
    const words = s.split(/\s+/), lines = [];
    let cur = '';
    for (const wd of words) { if ((cur + ' ' + wd).trim().length > 12 && cur) { lines.push(cur); cur = wd; } else cur = (cur + ' ' + wd).trim(); }
    if (cur) lines.push(cur);
    const longest = Math.max(...lines.map(l => l.length));
    setDrawing(false);
    source = { kind: 'text', lines, aspect: Math.min(1.2, Math.max(0.3, lines.length * 1.25 / (0.62 * longest + 1))) };
    sampleBtns.forEach(b => b.setAttribute('aria-pressed', 'false'));
    run();
  }

  drawBtn.addEventListener('click', () => {
    if (!sketch) { sketch = document.createElement('canvas'); sketch.width = SK_W; sketch.height = SK_H; clearSketch(); }
    source = { kind: 'sketch' };
    sampleBtns.forEach(b => b.setAttribute('aria-pressed', 'false'));
    setDrawing(true); run();
  });
  document.getElementById('pt-clear').addEventListener('click', () => { if (sketch) { clearSketch(); run(); } });
  penBtns.forEach(b => b.addEventListener('click', () => { pen = b.dataset.v; penBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); }));
  brushBtns.forEach(b => b.addEventListener('click', () => { brush = +b.dataset.v; brushBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); }));
  const toSketch = ev => {
    const r = canvas.getBoundingClientRect();
    return [(ev.clientX - r.left) / r.width * SK_W, (ev.clientY - r.top) / r.height * SK_H, ev.clientX - r.left, ev.clientY - r.top, r.width];
  };
  function segment(a, b) {
    const g = sketch.getContext('2d');
    g.strokeStyle = PEN[pen][0]; g.lineCap = 'round'; g.lineJoin = 'round'; g.lineWidth = brush * SK_W / result.width;
    g.beginPath(); g.moveTo(a[0], a[1]); g.lineTo(b[0] + 0.01, b[1]); g.stroke();
    const c = canvas.getContext('2d');                    // preview on the painting, in CSS pixels
    c.strokeStyle = PEN[pen][1]; c.lineCap = 'round'; c.lineJoin = 'round'; c.lineWidth = brush * b[4] / result.width;
    c.beginPath(); c.moveTo(a[2], a[3]); c.lineTo(b[2] + 0.01, b[3]); c.stroke();
  }
  canvas.addEventListener('pointerdown', ev => {
    if (source.kind !== 'sketch' || !result) return;
    ev.preventDefault(); canvas.setPointerCapture(ev.pointerId);
    stroke = toSketch(ev); segment(stroke, stroke);
  });
  canvas.addEventListener('pointermove', ev => {
    if (!stroke) return;
    const p = toSketch(ev); segment(stroke, p); stroke = p;
  });
  const end = () => { if (stroke) { stroke = null; run(); } };
  canvas.addEventListener('pointerup', end); canvas.addEventListener('pointercancel', end);

  sampleBtns.forEach(b => b.addEventListener('click', () => setSample(b.dataset.v)));
  styleBtns.forEach(b => b.addEventListener('click', () => {
    style = b.dataset.v; styleBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); run();
  }));
  widthIn.addEventListener('input', () => { widthV.textContent = widthIn.value; });
  widthIn.addEventListener('change', run);
  invert.addEventListener('change', run);
  fileIn.addEventListener('change', () => setImage(fileIn.files[0]));
  textIn.addEventListener('keydown', ev => { if (ev.key === 'Enter') setText(textIn.value); });
  textIn.addEventListener('change', () => setText(textIn.value));
  drop.addEventListener('dragover', ev => { ev.preventDefault(); drop.classList.add('over'); });
  drop.addEventListener('dragleave', () => drop.classList.remove('over'));
  drop.addEventListener('drop', ev => { ev.preventDefault(); drop.classList.remove('over'); setImage(ev.dataTransfer.files[0]); });
  let rt = null;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => result && show(), 200); });

  document.getElementById('pt-png').addEventListener('click', () => {
    if (!result) return;
    const scale = Math.min(12, 6000 / result.width);
    const c = document.createElement('canvas');
    c.width = Math.round(result.width * scale); c.height = Math.round(result.height * scale);
    paintTo(c.getContext('2d'), result, scale, c.width, c.height, Math.max(0.5, 0.06 * scale));
    c.toBlob(b => save(b, 'penrose-painting.png'), 'image/png');
  });
  document.getElementById('pt-svg').addEventListener('click', () => {
    if (!result) return;
    const R = result, pal = R.style === 'ink' ? INK : PLAIN, k = 10, W = R.width * k, H = R.height * k;
    const groups = new Map();
    for (let i = 0; i < R.T.n; i++) {
      const col = pal[`${R.S.ink[i]}${R.T.thin[i]}`], o = 8 * i;
      let s = '';
      for (let j = 0; j < 4; j++) {
        const x = W / 2 + R.P[o + 2 * j] * k, y = H / 2 - R.P[o + 2 * j + 1] * k;
        s += (j ? 'L' : 'M') + x.toFixed(2) + ' ' + y.toFixed(2);
      }
      (groups.get(col) || groups.set(col, []).get(col)).push(s + 'Z');
    }
    let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">\n` +
      `<defs><clipPath id="frame"><rect width="${W}" height="${H}"/></clipPath></defs>\n<rect width="${W}" height="${H}" fill="${pal['00']}"/>\n<g clip-path="url(#frame)" stroke="${OUTLINE[R.style]}" stroke-width="${0.6}" stroke-linejoin="round">\n`;
    for (const [col, paths] of groups) svg += `<path fill="${col}" d="${paths.join('')}"/>\n`;
    svg += '</g>\n</svg>\n';
    save(new Blob([svg], { type: 'image/svg+xml' }), 'penrose-painting.svg');
  });
  function save(blob, name) {
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
    document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 5000);
  }
  widthV.textContent = widthIn.value;
  setSample('sphere');
}
