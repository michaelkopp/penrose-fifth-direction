"""Figures for painting with c: test chart (tone wedge and shaded sphere) in two renderings, and the tone curves."""
import sys, time, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from paint import paint, polys, c_of_grey, tone_curve
from multigrid import check

PLAIN = {(0, 0): '#f3efe7', (0, 1): '#23408e', (1, 0): '#f3efe7', (1, 1): '#23408e'}
INK = {(0, 0): '#f6f1e7', (0, 1): '#d3dae9', (1, 0): '#2c3858', (1, 1): '#121a30'}


def chart(h=0.5):
    """Grey values g (0 white, 1 black) on X in [-150, 150], Y in [-105, 105]."""
    xs = np.arange(-150, 150 + 1e-9, h); ys = np.arange(-105, 105 + 1e-9, h)
    X, Y = np.meshgrid(xs, ys)
    g = np.zeros_like(X)                                     # white paper: c = 0, a Penrose tiling
    cx, cy, R = 35.0, 0.0, 88.0                              # sphere, light from the upper left
    r2 = (X - cx) ** 2 + (Y - cy) ** 2
    on = r2 < R ** 2
    nz = np.sqrt(np.clip(R ** 2 - r2, 0, None)) / R
    nx, ny = (X - cx) / R, (Y - cy) / R
    L = np.array([-0.55, 0.45, 0.70]); L /= np.linalg.norm(L)
    lam = np.clip(nx * L[0] + ny * L[1] + nz * L[2], 0, None)
    g = np.where(on, 1.0 - 0.92 * lam ** 0.8, g)
    wedge = (X > -144) & (X < -116) & (np.abs(Y) < 100)      # ten steps 0, 0.1, ..., 0.9 from the top
    step = np.clip(np.floor((100 - Y) / 20), 0, 9)
    g = np.where(wedge, step / 9 * 0.999, g)
    return xs, ys, g


def rosette(h=0.5, L=130.0):
    """Five-fold ornament: petals darkening towards their rims, a dark centre, a ring of half tone."""
    xs = np.arange(-L, L + 1e-9, h)
    X, Y = np.meshgrid(xs, xs)
    r, th = np.hypot(X, Y), np.arctan2(Y, X)
    rho = 100 * (0.40 + 0.60 * np.cos(2.5 * (th - np.pi / 2)) ** 2)
    g = np.where(r < rho, 0.15 + 0.85 * (r / rho) ** 2, 0.0)
    rho2 = 62 * (0.40 + 0.60 * np.cos(2.5 * (th - np.pi / 2) + np.pi / 2) ** 2)    # inner petals, rotated by 36 degrees
    g = np.where(r < rho2, 0.95 - 0.8 * (r / rho2), g)
    g = np.where(r < 14, 1.0, g)
    g = np.where((r > 112) & (r < 122), 0.5 + 0.45 * np.cos(10 * th) ** 2, g)
    return xs, g


def draw(S, cols, fn, lw=0.12, title=None, dpi=200, width=16.0, ec='#3a3a3a'):
    X0, X1, Y0, Y1 = S['box']
    sel = S['inside']
    P = polys(S)[sel]
    fc = [cols[(int(i), int(t))] for i, t in zip(S['ink'][sel], S['thin'][sel])]
    fig = plt.figure(figsize=(width, width * (Y1 - Y0) / (X1 - X0)))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(P, facecolors=fc, edgecolors=ec, linewidths=lw))
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect('equal'); ax.axis('off')
    if title:
        ax.text(X0 + 2, Y1 - 2, title, fontsize=11, va='top', bbox=dict(fc='white', ec='none', alpha=0.85))
    fig.savefig(fn + '.png', dpi=dpi); fig.savefig(fn + '.pdf'); plt.close(fig)


def tone_fig(fn='paint_tone'):
    D = np.load('paint_calib.npz'); c, r = D['c'], D['res']
    fig, ax = plt.subplots(figsize=(9, 5.2))
    for j, lab, col in ((8, 'tiles with a non-Penrose vertex star at a corner (ink)', '#121a30'),
                        (0, 'vertices with a non-Penrose vertex star', '#23408e'),
                        (1, 'vertices with a non-Penrose 1-map', '#888888')):
        ax.plot(c, r[:, j], '.-', color=col, lw=1.4, ms=5, label=lab)
    ax.plot(c, 10 * r[:, 2], '.--', color='#a61e4d', lw=1.2, ms=4, label='vertices with eight or more edges (x 10)')
    ax.set_xlabel('offset sum c', fontsize=12); ax.set_ylabel('share', fontsize=12)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.grid(alpha=0.3); ax.legend(fontsize=9.5, loc='center', bbox_to_anchor=(0.5, 0.56))
    fig.tight_layout(); fig.savefig(fn + '.png', dpi=160); fig.savefig(fn + '.pdf'); plt.close(fig)


if __name__ == '__main__':
    tone_fig()
    xs, ys, g = chart()
    t = time.time()
    S = paint(c_of_grey(g), xs[0], ys[0], xs[1] - xs[0], sigma=1.0, seed=3)
    print('tiles %d  max |grad c| %.3f  %.0fs' % (S['inside'].sum(), S['F'].maxgrad, time.time() - t), flush=True)
    if '--check' in sys.argv:
        print(check(S['T'], (-145, 145, -100, 100)), flush=True)
    draw(S, INK, 'paint_sphere_ink')
    draw(S, PLAIN, 'paint_sphere_plain')
    xs, g = rosette()
    S = paint(c_of_grey(g), xs[0], xs[0], xs[1] - xs[0], sigma=1.0, gamma=[0.2] * 5)
    print('rosette tiles %d  max |grad c| %.3f' % (S['inside'].sum(), S['F'].maxgrad), flush=True)
    if '--check' in sys.argv:
        print(check(S['T'], (-125, 125, -125, 125)), flush=True)
    draw(S, INK, 'paint_rosette_ink', width=14.0)
    draw(S, PLAIN, 'paint_rosette_plain', width=14.0)
