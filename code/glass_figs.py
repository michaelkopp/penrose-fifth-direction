"""Pictures for the website's section on glass spheres and the folded roofs (../img/):
  glass_lift.webp      Wieringa's roof and its copy lifted one step along the fifth direction; the same from above
  glass_decagon.webp   the central decagon as it sits in the roof, the rhombic icosahedron and the painter's sphere,
                       from above (top row) and from the side (bottom row)
  glass_delaunay.webp  every rhombus cut along its short diagonal; the circle through each triangle
  glass_roofs.webp     Wieringa's roof, the painter's roof folded from it and the 6-triangle roof folded from a level
                       plane, over the same tiling
Five-fold Penrose tiling, gamma_k = 1/5.  The 3D pictures are drawn by glass_figs.html in headless Chrome (needs
playwright and Chrome, as render_roofs.py).  Arguments lift, decagon, roofs, delaunay make only those pictures."""
import os, sys, json, asyncio, threading, functools, http.server, tempfile
import numpy as np
from PIL import Image
from sculpt import penrose_disc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), 'img')
CHROME = os.environ.get('CHROME', '/usr/bin/google-chrome')
TAU = (1 + 5 ** 0.5) / 2
E = np.array([[np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5)] for k in range(5)])
ALU, BRASS = [0.50, 0.55, 0.62], [0.66, 0.53, 0.33]   # as the roof viewer: aluminium over fat, brass over thin tiles
NIGHT = (0x1d, 0x22, 0x30)


def pos(K):
    K = np.asarray(K)
    return np.array([*(K @ E), K.sum() / 2])


def is_fat(K4):
    x = np.asarray(K4) @ E
    return min(np.linalg.norm(x[0] - x[2]), np.linalg.norm(x[1] - x[3])) > 1.0


class Scene:
    def __init__(self): self.tris, self.normals, self.albedo, self.seams = [], [], [], []

    def tri(self, a, b, c, alb, seams, out=None):
        """seams: weights of the edges opposite a, b, c; out: a point the normal should point away from"""
        a, b, c = map(np.asarray, (a, b, c))
        n = np.cross(b - a, c - a); n = n / np.linalg.norm(n)
        if out is None: n = n if n[2] >= 0 else -n
        elif n @ ((a + b + c) / 3 - out) < 0: n = -n
        self.tris.append([a.tolist(), b.tolist(), c.tolist()]); self.normals.append(n.tolist())
        self.albedo.append(alb); self.seams.append(list(seams))

    def quad(self, v, alb, out=None):
        """a flat panel a, b, c, d: two triangles, seams on the four sides only"""
        a, b, c, d = v
        self.tri(a, b, d, alb, (0, 1, 1), out); self.tri(c, d, b, alb, (0, 1, 1), out)

    def roof_tile(self, K4, height=None, lift=0.0, diag=0.6):
        """height: the height of every corner K on a corner roof; None for Wieringa's roof, whose tiles stay flat"""
        alb = ALU if is_fat(K4) else BRASS
        V = [pos(K) + [0, 0, lift] for K in K4]
        if height is None: self.quad(V, alb); return
        for v, K in zip(V, K4): v[2] = height(K) + lift
        x = np.asarray(K4) @ E
        long02 = np.linalg.norm(x[0] - x[2]) > np.linalg.norm(x[1] - x[3])
        for t in ([0, 1, 3], [2, 3, 1]) if long02 else ([1, 2, 0], [3, 0, 2]):   # listed from the corner opposite the cut
            self.tri(V[t[0]], V[t[1]], V[t[2]], alb, (diag, 1, 1))

    def dump(self, fn):
        json.dump(dict(tris=self.tris, normals=self.normals, albedo=self.albedo, seams=self.seams), open(fn, 'w'))


TILES = np.asarray(penrose_disc(30.0)['tiles'], int)
CENTRES = (TILES @ E).mean(1)


def disc(R): return [t for t, c in zip(TILES, CENTRES) if np.hypot(*c) <= R]


def corner_levels():
    """the corner roofs, as in the glass viewer: the kind of every corner is the set of angles of the tiles that meet
    there, in units of 36 degrees (2 and 3 at the sharp and blunt corners of a fat rhombus, 1 and 4 at those of a thin
    one).  Corners of kind 3 3 4 go up by 2 RIDGE, corners of kind 2 4 4 down by RIDGE; every rhombus then folds along
    its short diagonal into a ridge."""
    ang = {}
    for t in TILES:
        x = t @ E; fat = is_fat(t)
        long02 = np.linalg.norm(x[0] - x[2]) > np.linalg.norm(x[1] - x[3])
        for i, K in enumerate(t):
            sharp = (i % 2 == 0) == long02
            ang.setdefault(tuple(K), []).append((2 if sharp else 3) if fat else (1 if sharp else 4))
    lev = {}
    for K, L in ang.items():
        if sum(L) != 10: continue                       # corners on the rim of the disc stay
        st = ''.join(map(str, sorted(L)))
        lev[K] = 2 if st == '334' else -1 if st == '244' else 0
    return lev


RIDGE = 0.15
LEVEL = corner_levels()
Z0 = np.mean([K.sum() / 2 for K in np.unique(TILES.reshape(-1, 5), axis=0)])
roof11 = lambda K: np.sum(K) / 2 + RIDGE * LEVEL.get(tuple(K), 0)   # the painter's roof, folded from Wieringa's: eleven triangles
roof6 = lambda K: Z0 + RIDGE * LEVEL.get(tuple(K), 0)               # folded from a level plane: six triangles


def central_decagon():
    """the lattice point at the centre, whether the decagon there is a pit or a peak of the roof, its ten tiles"""
    V = np.unique(TILES.reshape(-1, 5), axis=0)
    K0 = V[np.argmin(np.linalg.norm(V @ E, axis=1))]
    ten = [t for t in TILES if np.linalg.norm(t @ E, axis=1).max() < TAU + 1e-6]
    pit = all(k.sum() >= K0.sum() for t in ten for k in t)
    return K0, pit, ten


def icosahedron(B):
    """the rhombic icosahedron with lowest corner B, as in the glass viewer: twenty faces spanned by two of the a_k"""
    A3 = np.c_[E, np.full(5, 0.5)]
    U = np.eye(5, dtype=int); F = []
    for j in range(5):
        for k in range(j + 1, 5):
            nrm = np.cross(A3[j], A3[k])
            for sg in (1, -1):
                base = np.array(B)
                for i in range(5):
                    if i not in (j, k) and sg * (A3[i] @ nrm) > 0: base = base + U[i]
                F.append(([base, base + U[j], base + U[j] + U[k], base + U[k]], abs(j - k) in (1, 4)))
    return F


def ball(c, pit):
    """the painter's sphere, as in the glass viewer: the decagon, every rhombus cut along its short diagonal, its
    corners raised onto a sphere of radius tau; below, the same decagon turned by 36 degrees"""
    out = []
    for phi, sg in ((0.0 if pit else np.pi / 5, 1), ((0.0 if pit else np.pi / 5) + np.pi / 5, -1)):
        I = [np.array([np.cos(phi + 2 * np.pi * k / 5), np.sin(phi + 2 * np.pi * k / 5)]) for k in range(5)]
        up = lambda p: np.array([c[0] + p[0], c[1] + p[1], c[2] + sg * np.sqrt(max(TAU ** 2 - p @ p, 0.0))])
        for k in range(5):
            k1, km = (k + 1) % 5, (k + 4) % 5
            fk, fm, tk = I[k] + I[k1], I[k] + I[km], I[k] + I[km] + I[k1]
            for tri, fat in (((np.zeros(2), I[k], I[k1]), True), ((I[k], fk, I[k1]), True), ((I[k], fm, tk), False), ((I[k], tk, fk), False)):
                out.append(([up(p) for p in tri], fat))
    return out


async def render(folder, jobs):
    """jobs: (scene file, query, png file)"""
    from playwright.async_api import async_playwright
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a): pass
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=folder))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    async with async_playwright() as p:
        b = await p.chromium.launch(executable_path=CHROME, args=['--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        for scene, qs, out in jobs:
            pg = await b.new_page(viewport={'width': 2600, 'height': 2000})
            await pg.goto(f'http://127.0.0.1:{srv.server_address[1]}/glass_figs.html?d={scene}&{qs}')
            await pg.wait_for_function("document.getElementById('st').textContent == 'done'", timeout=120000)
            await (await pg.query_selector('#c')).screenshot(path=out); await pg.close()
        await b.close()
    srv.shutdown()


def save(im, name):
    im.save(os.path.join(OUT, name + '.webp'), quality=88, method=6)
    print(name, im.size)


def three_d(tmp, which):
    # the roof and its copy, one step up along b = (1,1,1,1,1): every height grows by 5/2
    S = Scene()
    for t in disc(4.3): S.roof_tile(t); S.roof_tile(t, lift=2.5)
    S.dump(os.path.join(tmp, 'lift.json'))
    # decagon, rhombic icosahedron, sphere
    K0, pit, ten = central_decagon()
    B = K0 if pit else K0 - 1
    cap = Scene()
    for t in ten: cap.roof_tile(t)
    cap.dump(os.path.join(tmp, 'cap.json'))
    ico = Scene(); centre = pos(B) + [0, 0, 1.25]
    for F, fat in icosahedron(B): ico.quad([pos(K) for K in F], ALU if fat else BRASS, out=centre)
    ico.dump(os.path.join(tmp, 'ico.json'))
    bl = Scene()
    for tri, fat in ball(centre, pit): bl.tri(*tri, ALU if fat else BRASS, (1, 1, 1), out=centre)
    bl.dump(os.path.join(tmp, 'ball.json'))
    # Wieringa's roof, the painter's roof and the 6-triangle roof
    for h, nm in ((None, 'wieringa'), (roof11, 'roof11'), (roof6, 'roof6')):
        R = Scene()
        for t in disc(8.5): R.roof_tile(t, h)
        R.dump(os.path.join(tmp, nm + '.json'))
    side, top = 'az=-62&el=11', 'az=-90&el=90'
    jobs = [('lift.json', f'{side}&w=1300&h=950&s=120', 'lift_side.png'), ('lift.json', f'{top}&w=1300&h=950&s=100', 'lift_top.png')] if 'lift' in which else []
    for nm in ('cap', 'ico', 'ball') if 'decagon' in which else ():
        jobs += [(nm + '.json', f'{top}&w=900&h=900&s=210', nm + '_top.png'), (nm + '.json', f'az=-62&el=15&w=900&h=900&s=210', nm + '_side.png')]
    jobs += [(nm + '.json', 'az=-62&el=34&w=1400&h=1000&s=72', nm + '.png') for nm in ('wieringa', 'roof11', 'roof6') if 'roofs' in which]
    asyncio.run(render(tmp, [(a, b, os.path.join(tmp, c)) for a, b, c in jobs]))
    print('decagon at the centre:', 'pit' if pit else 'peak', '| lowest corner of the rhombic icosahedron', B)


def bbox(im, pad=28):
    """the box around everything that is not background, with a margin"""
    a = np.asarray(im).astype(int); m = np.abs(a - np.array(NIGHT)).max(2) > 6
    ys, xs = np.nonzero(m)
    return max(0, xs.min() - pad), max(0, ys.min() - pad), min(im.width, xs.max() + pad + 1), min(im.height, ys.max() + pad + 1)


def grid(rows, gap=24):
    """crop a grid of pictures of equal size to the content, keeping columns and rows aligned"""
    boxes = [[bbox(im) for im in r] for r in rows]
    cols = [(min(boxes[i][j][0] for i in range(len(rows))), max(boxes[i][j][2] for i in range(len(rows)))) for j in range(len(rows[0]))]
    rws = [(min(b[1] for b in br), max(b[3] for b in br)) for br in boxes]
    W = sum(c1 - c0 for c0, c1 in cols) + gap * (len(cols) - 1); H = sum(r1 - r0 for r0, r1 in rws) + gap * (len(rws) - 1)
    out = Image.new('RGB', (W, H), NIGHT); y = 0
    for i, r in enumerate(rows):
        x = 0
        for j, im in enumerate(r):
            out.paste(im.crop((cols[j][0], rws[i][0], cols[j][1], rws[i][1])), (x, y)); x += cols[j][1] - cols[j][0] + gap
        y += rws[i][1] - rws[i][0] + gap
    return out


def row(ims, gap=24):
    W = sum(i.width for i in ims) + gap * (len(ims) - 1); H = max(i.height for i in ims)
    out = Image.new('RGB', (W, H), NIGHT); x = 0
    for i in ims: out.paste(i, (x, (H - i.height) // 2)); x += i.width + gap
    return out


def delaunay_picture():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, LineCollection
    from matplotlib.patches import Circle
    SHEET, INK, COBALT, BR = '#f6f1e7', '#18203a', '#23408e', '#b0873a'
    FAT, THIN = '#e9dcc0', '#9fb0d6'
    P = TILES @ E
    tf, tt, diag, edges = [], [], [], []
    for x in P:
        long02 = np.linalg.norm(x[0] - x[2]) > np.linalg.norm(x[1] - x[3])
        fat = min(np.linalg.norm(x[0] - x[2]), np.linalg.norm(x[1] - x[3])) > 1.0
        cut = [(0, 1, 3), (1, 2, 3)] if long02 else [(0, 1, 2), (0, 2, 3)]
        (tf if fat else tt).extend([x[list(c)] for c in cut])
        diag.append(x[[1, 3]] if long02 else x[[0, 2]]); edges.extend([x[[k, (k + 1) % 4]] for k in range(4)])

    def circ(t):
        a, b, c = t
        d = 2 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
        ux = ((a @ a) * (b[1] - c[1]) + (b @ b) * (c[1] - a[1]) + (c @ c) * (a[1] - b[1])) / d
        uy = ((a @ a) * (c[0] - b[0]) + (b @ b) * (a[0] - c[0]) + (c @ c) * (b[0] - a[0])) / d
        return np.array([ux, uy]), np.linalg.norm(a - [ux, uy])

    def panel(ax, half, circles, lw):
        ax.add_collection(PolyCollection(tf, facecolors=FAT, edgecolors='none'))
        ax.add_collection(PolyCollection(tt, facecolors=THIN, edgecolors='none'))
        ax.add_collection(LineCollection(diag, colors=BR, linewidths=0.9 * lw))
        ax.add_collection(LineCollection(edges, colors=INK, linewidths=lw, capstyle='round'))
        if circles:
            corners = np.unique(np.round(P.reshape(-1, 2), 6), axis=0)
            for t in tf + tt:
                m, r = circ(t)
                if abs(m[0]) < half + r and abs(m[1]) < half + r:
                    ax.add_patch(Circle(m, r, fill=False, edgecolor=COBALT, linewidth=0.5 * lw, alpha=0.3))
            # four examples, two from fat and two from thin rhombi, drawn boldly
            pick = lambda T, p: min(T, key=lambda t: np.linalg.norm(t.mean(0) - p))
            for t in (pick(tf, (-1.3, 1.2)), pick(tt, (1.4, 1.6)), pick(tf, (1.1, -1.4)), pick(tt, (-1.6, -1.1))):
                m, r = circ(t)
                ax.add_patch(Circle(m, r, fill=False, edgecolor=COBALT, linewidth=2.2 * lw, alpha=0.95, zorder=6))
                ax.add_patch(plt.Polygon(t, closed=True, fill=False, edgecolor=COBALT, linewidth=1.8 * lw, zorder=6))
            ax.scatter(corners[:, 0], corners[:, 1], s=9 * lw * lw, color=INK, zorder=5, linewidths=0)
        ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect('equal'); ax.axis('off')

    fig = plt.figure(figsize=(16, 8), dpi=150); fig.patch.set_facecolor(SHEET)
    ax1 = fig.add_axes([0.01, 0.02, 0.48, 0.96]); ax2 = fig.add_axes([0.51, 0.02, 0.48, 0.96])
    panel(ax1, 7.0, False, 1.2); panel(ax2, 3.1, True, 1.8)
    tmp = os.path.join(tempfile.gettempdir(), 'glass_delaunay.png'); fig.savefig(tmp, facecolor=SHEET); plt.close(fig)
    save(Image.open(tmp).convert('RGB'), 'glass_delaunay')


if __name__ == '__main__':
    which = set(sys.argv[1:]) or {'lift', 'decagon', 'roofs', 'delaunay'}
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(HERE, 'glass_figs.html')) as f: open(os.path.join(tmp, 'glass_figs.html'), 'w').write(f.read())
        three_d(tmp, which)
        L = lambda n: Image.open(os.path.join(tmp, n)).convert('RGB')
        C = lambda n: (lambda im: im.crop(bbox(im)))(L(n))
        if 'lift' in which: save(row([C('lift_side.png'), C('lift_top.png')], gap=60), 'glass_lift')
        if 'decagon' in which: save(grid([[L('cap_top.png'), L('ico_top.png'), L('ball_top.png')], [L('cap_side.png'), L('ico_side.png'), L('ball_side.png')]], gap=60), 'glass_decagon')
        if 'roofs' in which: save(row([C('wieringa.png'), C('roof11.png'), C('roof6.png')], gap=60), 'glass_roofs')
    if 'delaunay' in which: delaunay_picture()
