"""Images for the website (run in this folder after paint_relief.py and sculpt.py): vortex tilings and annealed vortex states in the ink rendering, a detail of the
rosette, and web-size copies of the existing renders."""
import sys, os, pickle, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from PIL import Image
from multigrid import E
from paint_fig import INK, PLAIN

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'img')
TRANSPARENT = False
AT = pickle.load(open(os.path.join(HERE, 'penrose_atlas.pkl'), 'rb'))
ZERO = AT['zero']
UNIT = np.eye(5, dtype=int)


def canon(K):
    K = np.atleast_2d(np.asarray(K, int))
    return K - K[:, :1]


def masks_mod_b(tiles):
    m = {}
    for t in tiles:
        t = np.asarray(t, int)
        for a in range(4):
            u, w = t[a], t[(a + 1) % 4]
            dlt = w - u
            k = int(np.nonzero(dlt)[0][0]); d = 2 * k + (0 if dlt[k] > 0 else 1)
            ku, kw = tuple(canon(u)[0]), tuple(canon(w)[0])
            m[ku] = m.get(ku, 0) | (1 << d)
            m[kw] = m.get(kw, 0) | (1 << (d ^ 1))
    return m


def save(fig, name, px):
    fn = os.path.join('/tmp', name + '.png')
    fig.savefig(fn, dpi=px / fig.get_size_inches()[0], transparent=TRANSPARENT); plt.close(fig)
    im = Image.open(fn)
    im = im.convert('RGBA') if TRANSPARENT else im.convert('RGB')
    im.save(os.path.join(OUT, name + '.webp'), quality=86, method=6)
    return fn


EDGE = '#8f96aa'          # outline colour that stays visible on light and on dark tiles


def draw_disc(polys, fc, R, name, px=1600, lw=0.4, ec=EDGE, bg=None):
    fig = plt.figure(figsize=(10, 10))
    ax = fig.add_axes([0, 0, 1, 1])
    if bg:
        fig.patch.set_facecolor(bg)
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors=ec, linewidths=lw))
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect('equal'); ax.axis('off')
    return save(fig, name, px)


def ink_colours(tiles, kinds, masks):
    fc = []
    for t, k in zip(tiles, kinds):
        bad = any(masks.get(tuple(canon(q)[0]), 0) not in ZERO for q in np.asarray(t, int))
        fc.append(INK[(int(bad), int(k == 'thin'))])
    return fc


def vortex_images():
    from vortex import vortex_tiling
    for kap, R, name in ((0.0, 40.0, 'vortex_ink'), (0.08, 80.0, 'spiral_ink')):
        T = vortex_tiling(R + 6, kap)
        tiles = [np.asarray(t, int) for t in T['tiles']]
        P = [t @ E for t in tiles]
        cen = np.array([p.mean(0) for p in P])
        keep = np.hypot(*cen.T) < R + 2
        masks = masks_mod_b(tiles)
        fc = ink_colours(tiles, T['kinds'], masks)
        sel = np.nonzero(keep)[0]
        draw_disc([P[i] for i in sel], [fc[i] for i in sel], R, name, px=1700, lw=0.45 if R < 50 else 0.35)
        print(name, len(sel), flush=True)


def anneal_images():
    from vortex_anneal import analyse
    from vortex_anneal_fig import tiles as vtiles
    for f, name in (('vxa/r00_final.txt', 'anneal_constructed'), ('vxa/h_one_T1.2_s7_final.txt', 'anneal_T12')):
        A = analyse(f, -1.5)
        masks = {tuple(canon(k)[0]): int(mm) for k, mm in zip(A['K'], A['m'])}
        R = 52.0
        T = vtiles(A['K'], A['m'], R + 1)
        # recover lattice corners of each tile from positions is not needed: classify via nearest vertex masks
        pos = {}
        for k in A['K']:
            p = tuple(np.round(np.asarray(k, float) @ E, 5)); pos[p] = tuple(canon(k)[0])
        fc = []
        for p, kind in T:
            bad = any(masks.get(pos.get(tuple(np.round(q, 5))), -1) not in ZERO for q in p)
            fc.append(INK[(int(bad), int(kind == 'thin'))])
        draw_disc([p for p, k in T], fc, R + 1, name, px=1700, lw=0.4)
        print(name, len(T), flush=True)


def rosette_detail():
    from paint import paint, c_of_grey
    from paint_fig import rosette
    xs, g = rosette(h=0.25, L=34.0)
    xs_full, g_full = rosette()
    S = paint(c_of_grey(g), xs[0], xs[0], xs[1] - xs[0], sigma=1.0, gamma=[0.2] * 5)
    from paint import polys
    for style, cols, name in (('ink', INK, 'rosette_detail_ink'), ('plain', PLAIN, 'rosette_detail_plain')):
        sel = S['inside']
        P = polys(S)[sel]
        fc = [cols[(int(i), int(t))] for i, t in zip(S['ink'][sel], S['thin'][sel])]
        fig = plt.figure(figsize=(10, 10)); ax = fig.add_axes([0, 0, 1, 1])
        ax.add_collection(PolyCollection(P, facecolors=fc, edgecolors=EDGE if style == 'ink' else '#b9c0d0', linewidths=0.6))
        ax.set_xlim(-32, 32); ax.set_ylim(-32, 32); ax.set_aspect('equal'); ax.axis('off')
        save(fig, name, 1400)
        print(name, sel.sum(), flush=True)


def render_box(S, cols, name, px, ec=EDGE, lw_px=1.0):
    from paint import polys
    X0, X1, Y0, Y1 = S['box']
    sel = S['inside']; P = polys(S)[sel]
    fc = [cols[(int(i), int(t))] for i, t in zip(S['ink'][sel], S['thin'][sel])]
    w = 10.0; dpi = px / w
    fig = plt.figure(figsize=(w, w * (Y1 - Y0) / (X1 - X0))); ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(P, facecolors=fc, edgecolors=ec, linewidths=lw_px * 72 / dpi))
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect('equal'); ax.axis('off')
    save(fig, name, px)


def paintings():
    """Test chart and rosette in the ink rendering, and the rosette in the plain rendering."""
    from paint import paint, c_of_grey
    from paint_fig import chart, rosette
    xs, ys, g = chart()
    S = paint(c_of_grey(g), xs[0], ys[0], xs[1] - xs[0], sigma=1.0, seed=3)
    render_box(S, INK, 'sphere_ink', 2400)
    print('sphere_ink', S['inside'].sum(), flush=True)
    xs, g = rosette()
    S = paint(c_of_grey(g), xs[0], xs[0], xs[1] - xs[0], sigma=1.0, gamma=[0.2] * 5)
    render_box(S, INK, 'rosette_ink', 2000)
    render_box(S, PLAIN, 'rosette_plain', 2000, ec='#b9c0d0', lw_px=0.8)
    print('rosette', S['inside'].sum(), flush=True)


def plain_rosette():
    from paint import paint, c_of_grey, polys
    from paint_fig import rosette
    xs, g = rosette()
    S = paint(c_of_grey(g), xs[0], xs[0], xs[1] - xs[0], sigma=1.0, gamma=[0.2] * 5)
    sel = S['inside']; P = polys(S)[sel]
    fc = [PLAIN[(int(i), int(t))] for i, t in zip(S['ink'][sel], S['thin'][sel])]
    X0, X1, Y0, Y1 = S['box']
    fig = plt.figure(figsize=(10, 10)); ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(P, facecolors=fc, edgecolors=fc, linewidths=0.05))
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect('equal'); ax.axis('off')
    save(fig, 'rosette_plain', 1800)
    print('rosette_plain', sel.sum(), flush=True)


def convert():
    for src, name, w in (('paint_relief_pyramid_top.png', 'relief_pyramid', 1800),
                         ('sculpt_staircase.png', 'sculpt_staircase', 1400)):
        im = Image.open(os.path.join(HERE, src)).convert('RGB')
        if im.width > w:
            im = im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
        im.save(os.path.join(OUT, name + '.webp'), quality=86, method=6)
        print(name, im.size, os.path.getsize(os.path.join(OUT, name + '.webp')) // 1024, 'kB')


if __name__ == '__main__':
    what = sys.argv[1:] or ['convert', 'paintings', 'rosette', 'transparent', 'vortex', 'anneal']
    if 'convert' in what: convert()
    if 'paintings' in what: paintings()
    if 'plainrosette' in what: plain_rosette()
    if 'rosette' in what: rosette_detail()
    if 'transparent' in what: TRANSPARENT = True
    if 'vortex' in what: vortex_images()
    if 'anneal' in what: anneal_images()
